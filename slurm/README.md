# Parallel Runs with SLURM

For orders $n \le 6$, local single-core execution finishes in `32 s` total. For higher orders at $n \ge 7$, [`src/hpc_shardlog_runner.py`](../src/hpc_shardlog_runner.py) parallelizes both stages across CPU nodes on a shared filesystem. At $n = 9$, Stage II evaluates all $1{,}599{,}366$ connected graphs across $G_1$, $G_2$, and $G_3$ in $9\text{ min}$ on one 64-core node, or $7.2$ core-hours total.

## Parallelization Strategy

The workload is highly non-uniform: a small subset of dense multi-loop vacuum graphs accounts for most of the contraction cost in Stage II. The distributed pipeline handles both stages without inter-node message passing or write contention:

1. **Stateless combinatorial rank-sharding (`build-cache`).** In Stage I, Prüfer sequences, simple-graph edge subsets, and multiplicity compositions are indexed by exact combinatorial rank (`prufer_sequence_by_rank`, `combination_by_rank`, `positive_composition_by_rank`). Each SLURM task computes its assigned rank shards in parallel across local CPU workers and hashes canonical vacuum graphs into `BUCKET_COUNT` BLAKE2b buckets, writing atomic per-shard JSON files.
2. **Heavy-first cost-weighted chunking (`prepare-chunks`).** Deduplicated vacuum graphs are sorted in descending order of estimated workload $\binom{j + V - 1}{V - 1} V!$ using `partition_canonical_families_weighted` with $j = 3$ and greedily assigned to chunks. Placing the heaviest vacuum graphs at the front prevents long-tail stragglers.
3. **Dynamic work-stealing with JSONL shard logs (`run-worker` and `merge-shards`).** Each worker iterates over unfinished chunks and claims one via an atomic `mkdir` lock directory (`locks/chunk_<id>.lock`), appending completed results for $G_1, G_2, G_3$ to its own log file (`result_shards/shard_<task>.jsonl`). Failed or timed-out jobs can be resumed safely without duplicating work. Once all chunks finish, `merge-shards` sums the shard logs into a single canonical JSON output.

## Running on a Cluster

Edit the `#SBATCH` partition, node count, and core settings in the two batch scripts to match your cluster, then submit both jobs from the repository root on a shared filesystem using fresh working directories per order.

### Step 1: Build the Canonical Vacuum-Graph Cache

```bash
export ORDER=9
export BUCKET_DIR="$PWD/work/order_${ORDER}_buckets"
sbatch slurm/build_family_cache_cpu.sbatch
```

Optional environment overrides: `BUCKET_COUNT` (default `128`), `WORKERS` (default `128`), `CHUNKS_PER_WORKER` (default `8`), and `PYTHON_BIN` (default `python3`). Wait for Step 1 to finish before starting Step 2.

### Step 2: Evaluate Symbolic-$`D`$ Lattice Sums and Merge

Keep the same `ORDER` and `BUCKET_DIR` from Step 1:

```bash
sbatch slurm/run_direct_symbolic_shardlog_cpu.sbatch
```

Optional environment overrides: `WORK_DIR` (default `work/order_${ORDER}_chunks`), `RUN_DIR` (default `work/order_${ORDER}_symbolic_run`), `CHUNK_COUNT` (default `19902`), and `OUTPUT_JSON` (default `massless_G123_order_${ORDER}_symbolic_D.json`).

## Completeness Check

After `prepare-chunks` runs, verify that `family_count` in `$WORK_DIR/chunk_manifest.json` matches the expected vacuum-graph count $F(n)$ recorded under `canonical_internal_family_counts` in [data/symbolic_d/massless_symbolic_D_orders_0_to_9.json](../data/symbolic_d/massless_symbolic_D_orders_0_to_9.json), such as `19902` at $n = 9$. `merge-shards` also enforces that every chunk in `chunk_manifest.json` is present before writing the final output file.

[Overview](../README.md) | [Automated Algorithm](../docs/algorithm.md) | [Source Code Reference](../src/README.md) | [Expansion Data and Notation](../data/README.md)
