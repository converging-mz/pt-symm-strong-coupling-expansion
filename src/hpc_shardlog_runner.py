"""Distributed HPC pipeline CLI for high-order symbolic-D computation.

Provides four subcommands for multi-node SLURM execution:
  1. build-cache   : Rank-sharded canonical internal family generation & BLAKE2b bucketing.
  2. prepare-chunks: Deduplicates bucket partials into heavy-first weighted family chunks.
  3. run-worker    : Dynamically claims unfinished chunks via atomic directory locks and
                     appends results to per-task JSONL shard logs (shard_<task>.jsonl).
  4. merge-shards  : Reduces per-task JSONL shard logs into a single canonical JSON output.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path
import shutil
from time import perf_counter

from direct_symbolic_d import evaluate_families_symbolic_d
from graph_enumeration import (
    canonical_families_for_rank_shard,
    canonical_family_bucket,
    partition_canonical_families_weighted,
)
from qpoly import QPoly


def _write_json_atomic(path: Path, payload: dict) -> None:
    tmp = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    tmp.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    os.replace(tmp, path)


def _rank_worker(args: tuple[int, int, int]) -> tuple[int, tuple[tuple[tuple[int, ...], ...], ...], float]:
    order, shard_idx, shard_count = args
    t0 = perf_counter()
    fams = canonical_families_for_rank_shard(order, shard_idx, shard_count)
    return shard_idx, fams, perf_counter() - t0


def cmd_build_cache(args: argparse.Namespace) -> None:
    task_idx = args.task_index if args.task_index is not None else int(os.environ.get("SLURM_PROCID", "0"))
    task_cnt = args.task_count if args.task_count is not None else int(os.environ.get("SLURM_NTASKS", "1"))
    rank_shard_count = task_cnt * max(1, args.workers * args.chunks_per_worker)
    assigned = [s for s in range(task_idx, rank_shard_count, task_cnt)]
    args.bucket_dir.mkdir(parents=True, exist_ok=True)

    pending = [
        s for s in assigned
        if not (args.bucket_dir / f"summary_task_{task_idx:04d}_rank_{s:06d}.json").exists()
    ]
    worker_args = [(args.order, s, rank_shard_count) for s in pending]

    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(_rank_worker, wa) for wa in worker_args]
        for fut in as_completed(futures):
            shard_idx, families, elapsed = fut.result()
            by_bucket: dict[int, list[list[list[int]]]] = defaultdict(list)
            for adj in families:
                by_bucket[canonical_family_bucket(adj, args.bucket_count)].append(
                    [list(row) for row in adj]
                )
            bfiles = []
            for b_idx, recs in sorted(by_bucket.items()):
                bp = args.bucket_dir / f"bucket_{b_idx:04d}_task_{task_idx:04d}_rank_{shard_idx:06d}.json"
                _write_json_atomic(bp, {"order": args.order, "bucket_index": b_idx, "families": recs})
                bfiles.append(bp.name)
            _write_json_atomic(
                args.bucket_dir / f"summary_task_{task_idx:04d}_rank_{shard_idx:06d}.json",
                {"completed": True, "rank_shard": shard_idx, "calc_seconds": elapsed, "bucket_files": bfiles},
            )


def cmd_prepare_chunks(args: argparse.Namespace) -> None:
    unique: set[tuple[tuple[int, ...], ...]] = set()
    for bp in sorted(args.bucket_dir.glob("bucket_*.json")):
        payload = json.loads(bp.read_text(encoding="utf-8"))
        for rec in payload["families"]:
            unique.add(tuple(tuple(int(x) for x in row) for row in rec))
    families = tuple(sorted(unique, key=lambda adj: (len(adj), adj)))
    chunks = partition_canonical_families_weighted(3, families, args.chunk_count)
    chunks_dir = args.work_dir / "chunks"
    chunks_dir.mkdir(parents=True, exist_ok=True)
    for idx, chunk in enumerate(chunks):
        _write_json_atomic(
            chunks_dir / f"chunk_{idx:06d}.json",
            {"order": args.order, "chunk_index": idx, "families": [[list(r) for r in adj] for adj in chunk]},
        )
    _write_json_atomic(
        args.work_dir / "chunk_manifest.json",
        {"order": args.order, "family_count": len(families), "chunk_count": len(chunks)},
    )


def cmd_run_worker(args: argparse.Namespace) -> None:
    task_idx = args.task_index if args.task_index is not None else int(os.environ.get("SLURM_PROCID", "0"))
    manifest = json.loads((args.work_dir / "chunk_manifest.json").read_text(encoding="utf-8"))
    chunk_count = int(manifest["chunk_count"])
    shard_dir = args.run_dir / "result_shards"
    locks_dir = args.run_dir / "locks"
    shard_dir.mkdir(parents=True, exist_ok=True)
    locks_dir.mkdir(parents=True, exist_ok=True)

    completed: set[int] = set()
    for sp in sorted(shard_dir.glob("shard_*.jsonl")):
        for line in sp.read_text(encoding="utf-8").splitlines():
            if line.strip():
                try:
                    completed.add(int(json.loads(line)["chunk_index"]))
                except json.JSONDecodeError:
                    continue

    shard_path = shard_dir / f"shard_{task_idx:04d}.jsonl"
    with shard_path.open("a", encoding="utf-8", buffering=1) as handle:
        for c_idx in range(chunk_count):
            if c_idx in completed:
                continue
            lock_path = locks_dir / f"chunk_{c_idx:06d}.lock"
            try:
                lock_path.mkdir()
            except FileExistsError:
                continue
            ok = False
            try:
                cp = json.loads((args.work_dir / "chunks" / f"chunk_{c_idx:06d}.json").read_text(encoding="utf-8"))
                fams = tuple(tuple(tuple(int(x) for x in r) for r in rec) for rec in cp["families"])
                t0 = perf_counter()
                target_out = {}
                for target_i in (1, 2, 3):
                    totals, meta = evaluate_families_symbolic_d(target_i, fams)
                    terms = [
                        {
                            "lambda_degrees": list(deg),
                            "polynomial_degree": poly.degree,
                            "coefficients_power_basis": poly.to_sparse_power_basis(),
                        }
                        for deg, poly in sorted(totals.items(), reverse=True)
                    ]
                    target_out[str(target_i)] = {**meta, "terms": terms}
                rec_line = {
                    "order": args.order,
                    "chunk_index": c_idx,
                    "calc_seconds": perf_counter() - t0,
                    "target_results": target_out,
                }
                handle.write(json.dumps(rec_line, separators=(",", ":")) + "\n")
                handle.flush()
                ok = True
            finally:
                if not ok:
                    shutil.rmtree(lock_path, ignore_errors=True)


def cmd_merge_shards(args: argparse.Namespace) -> None:
    manifest = json.loads((args.work_dir / "chunk_manifest.json").read_text(encoding="utf-8"))
    chunk_count = int(manifest["chunk_count"])
    order = int(manifest["order"])
    seen: set[int] = set()
    totals: dict[int, dict[tuple[int, ...], QPoly]] = {i: defaultdict(QPoly.zero) for i in (1, 2, 3)}
    graphs = {1: 0, 2: 0, 3: 0}
    shapes = {1: 0, 2: 0, 3: 0}

    for sp in sorted((args.run_dir / "result_shards").glob("shard_*.jsonl")):
        for line in sp.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            payload = json.loads(line)
            c_idx = int(payload["chunk_index"])
            if c_idx in seen:
                continue
            seen.add(c_idx)
            for k, block in payload["target_results"].items():
                ti = int(k)
                graphs[ti] += int(block["graph_count"])
                shapes[ti] += int(block["lattice_shape_count"])
                for term in block["terms"]:
                    deg = tuple(int(d) for d in term["lambda_degrees"])
                    totals[ti][deg] = totals[ti][deg] + QPoly.from_sparse_power_basis(
                        term["coefficients_power_basis"]
                    )

    if len(seen) != chunk_count:
        raise RuntimeError(f"Incomplete shards: {len(seen)} / {chunk_count} chunks.")

    results = {}
    for ti in (1, 2, 3):
        terms = [
            {
                "lambda_degrees": list(deg),
                "polynomial_degree": poly.degree,
                "coefficients_power_basis": poly.to_sparse_power_basis(),
            }
            for deg, poly in sorted(totals[ti].items(), reverse=True)
            if not poly.is_zero
        ]
        results[f"G{ti}"] = {
            "orders": {
                str(order): {
                    "x_power": order,
                    "graph_count": graphs[ti],
                    "lattice_shape_count": shapes[ti],
                    "term_count": len(terms),
                    "max_polynomial_degree": max((t["polynomial_degree"] for t in terms), default=0),
                    "terms": terms,
                }
            }
        }
    _write_json_atomic(args.output, {"orders": [order], "targets": [1, 2, 3], "results": results})


def main() -> None:
    parser = argparse.ArgumentParser(description="HPC rank-sharded & dynamic shard-log driver.")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_cache = sub.add_parser("build-cache")
    p_cache.add_argument("--order", type=int, required=True)
    p_cache.add_argument("--bucket-dir", type=Path, required=True)
    p_cache.add_argument("--bucket-count", type=int, default=128)
    p_cache.add_argument("--workers", type=int, default=max(1, os.cpu_count() or 1))
    p_cache.add_argument("--chunks-per-worker", type=int, default=8)
    p_cache.add_argument("--task-index", type=int, default=None)
    p_cache.add_argument("--task-count", type=int, default=None)
    p_cache.set_defaults(func=cmd_build_cache)

    p_prep = sub.add_parser("prepare-chunks")
    p_prep.add_argument("--order", type=int, required=True)
    p_prep.add_argument("--bucket-dir", type=Path, required=True)
    p_prep.add_argument("--work-dir", type=Path, required=True)
    p_prep.add_argument("--chunk-count", type=int, default=4096)
    p_prep.set_defaults(func=cmd_prepare_chunks)

    p_run = sub.add_parser("run-worker")
    p_run.add_argument("--order", type=int, required=True)
    p_run.add_argument("--work-dir", type=Path, required=True)
    p_run.add_argument("--run-dir", type=Path, required=True)
    p_run.add_argument("--task-index", type=int, default=None)
    p_run.set_defaults(func=cmd_run_worker)

    p_merge = sub.add_parser("merge-shards")
    p_merge.add_argument("--work-dir", type=Path, required=True)
    p_merge.add_argument("--run-dir", type=Path, required=True)
    p_merge.add_argument("--output", type=Path, required=True)
    p_merge.set_defaults(func=cmd_merge_shards)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
