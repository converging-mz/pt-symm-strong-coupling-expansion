"""Stage 1: Connected multigraph enumeration, B&B canonicalization, and symmetry factors.

Implements the fastest production topology pipeline:
  1. Off-diagonal-first internal family generation:
     - Prufer-sequence tree bijection (rank/unrank with min-heap) for E_off = m - 1.
     - Combinadic connected-support + positive-composition ranking for E_off >= m.
     - Loop-orbit pruning under Aut_v(A_off) when E_loop >= 2.
  2. Prefix branch-and-bound canonicalization under S_m with bitmask-cached row tails.
  3. Invariant-partitioned backtracking automorphism group Aut_v(A) and external-leg orbits.
  4. Orbit-stabilizer exact symmetry factor s(Gamma) = i! / |Aut(Gamma)|.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import hashlib
from heapq import heapify, heappop, heappush
from math import comb, factorial


@dataclass(frozen=True)
class GraphRep:
    ext: tuple[int, ...]
    adj: tuple[tuple[int, ...], ...]

    @property
    def m(self) -> int:
        return len(self.ext)

    def loops(self, v: int) -> int:
        return self.adj[v][v]

    def edge_mult(self, u: int, v: int) -> int:
        return self.adj[u][v]

    def internal_degree(self, v: int) -> int:
        return 2 * self.loops(v) + sum(self.adj[v][u] for u in range(self.m) if u != v)

    def total_degree(self, v: int) -> int:
        return self.internal_degree(v) + self.ext[v]


@dataclass(frozen=True)
class InternalFamily:
    m: int
    loops: tuple[int, ...]
    off_diag: tuple[int, ...]


def to_matrix(m: int, loops: tuple[int, ...], off_diag: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
    rows = [[0] * m for _ in range(m)]
    idx = 0
    for u in range(m):
        rows[u][u] = loops[u]
        for v in range(u + 1, m):
            rows[u][v] = rows[v][u] = off_diag[idx]
            idx += 1
    return tuple(tuple(row) for row in rows)


def weak_compositions(total: int, parts: int):
    if parts == 0:
        if total == 0:
            yield ()
        return
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in weak_compositions(total - first, parts - 1):
            yield (first,) + rest


@lru_cache(maxsize=None)
def weak_composition_count(total: int, parts: int) -> int:
    if total < 0 or parts < 0:
        raise ValueError("total and parts must be nonnegative.")
    if parts == 0:
        return 1 if total == 0 else 0
    return comb(total + parts - 1, parts - 1)


def weak_composition_by_rank(total: int, parts: int, rank: int) -> tuple[int, ...]:
    count = weak_composition_count(total, parts)
    if rank < 0 or rank >= count:
        raise ValueError(f"rank {rank} out of range for {count} weak compositions.")
    if parts == 0:
        return ()
    if parts == 1:
        return (total,)
    remaining_rank = rank
    for first in range(total + 1):
        block_count = weak_composition_count(total - first, parts - 1)
        if remaining_rank < block_count:
            return (first,) + weak_composition_by_rank(total - first, parts - 1, remaining_rank)
        remaining_rank -= block_count
    raise AssertionError("unreachable weak-composition rank")


def combination_count(n: int, k: int) -> int:
    if n < 0 or k < 0 or k > n:
        return 0
    return comb(n, k)


def combination_by_rank(n: int, k: int, rank: int) -> tuple[int, ...]:
    count = combination_count(n, k)
    if rank < 0 or rank >= count:
        raise ValueError(f"rank {rank} out of range for {count} combinations.")
    if k == 0:
        return ()
    out: list[int] = []
    start = 0
    remaining_rank = rank
    for remaining in range(k, 0, -1):
        for candidate in range(start, n):
            block_count = combination_count(n - candidate - 1, remaining - 1)
            if remaining_rank < block_count:
                out.append(candidate)
                start = candidate + 1
                break
            remaining_rank -= block_count
    return tuple(out)


def positive_composition_count(total: int, parts: int) -> int:
    if parts == 0:
        return 1 if total == 0 else 0
    if total < parts:
        return 0
    return comb(total - 1, parts - 1)


def positive_composition_by_rank(total: int, parts: int, rank: int) -> tuple[int, ...]:
    if parts == 0:
        return ()
    weak = weak_composition_by_rank(total - parts, parts, rank)
    return tuple(v + 1 for v in weak)


def rank_range_for_shard(total_count: int, shard_index: int, shard_count: int) -> tuple[int, int]:
    start = (total_count * shard_index) // shard_count
    stop = (total_count * (shard_index + 1)) // shard_count
    return start, stop


@lru_cache(maxsize=None)
def _offdiag_edge_pairs(m: int) -> tuple[tuple[int, int], ...]:
    return tuple((u, v) for u in range(m) for v in range(u + 1, m))


def _offdiag_edge_index(m: int, u: int, v: int) -> int:
    if u > v:
        u, v = v, u
    return u * (2 * m - u - 1) // 2 + (v - u - 1)


def _support_connected(m: int, support_indices: tuple[int, ...]) -> bool:
    if m == 1:
        return True
    parents = list(range(m))

    def find(v: int) -> int:
        while parents[v] != v:
            parents[v] = parents[parents[v]]
            v = parents[v]
        return v

    pairs = _offdiag_edge_pairs(m)
    for index in support_indices:
        u, v = pairs[index]
        ru, rv = find(u), find(v)
        if ru != rv:
            parents[rv] = ru
    root = find(0)
    return all(find(v) == root for v in range(1, m))


def prufer_tree_count(m: int) -> int:
    return 1 if m == 1 else m ** (m - 2)


def prufer_sequence_by_rank(m: int, rank: int) -> tuple[int, ...]:
    length = max(0, m - 2)
    values = [0] * length
    rem = rank
    for index in range(length - 1, -1, -1):
        values[index] = rem % m
        rem //= m
    return tuple(values)


def tree_offdiag_from_prufer(m: int, sequence: tuple[int, ...]) -> tuple[int, ...]:
    if m == 1:
        return ()
    degree = [1] * m
    for vertex in sequence:
        degree[vertex] += 1
    leaves = [vertex for vertex, d in enumerate(degree) if d == 1]
    heapify(leaves)
    off_diag = [0] * (m * (m - 1) // 2)
    for vertex in sequence:
        leaf = heappop(leaves)
        off_diag[_offdiag_edge_index(m, leaf, vertex)] = 1
        degree[leaf] -= 1
        degree[vertex] -= 1
        if degree[vertex] == 1:
            heappush(leaves, vertex)
    leaf_a = heappop(leaves)
    leaf_b = heappop(leaves)
    off_diag[_offdiag_edge_index(m, leaf_a, leaf_b)] = 1
    return tuple(off_diag)


def _permute_adj(adj: tuple[tuple[int, ...], ...], perm: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
    m = len(adj)
    return tuple(tuple(adj[perm[r]][perm[c]] for c in range(m)) for r in range(m))


@lru_cache(maxsize=None)
def adjacency_automorphisms(adj: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
    """Find Aut_v(A) via invariant-partitioned backtracking."""
    m = len(adj)
    invariants = tuple((adj[v][v], sum(adj[v]), tuple(sorted(adj[v], reverse=True))) for v in range(m))
    candidates_by_vertex = tuple(
        tuple(w for w in range(m) if invariants[w] == invariants[v])
        for v in range(m)
    )
    search_order = tuple(
        sorted(range(m), key=lambda v: (len(candidates_by_vertex[v]), -sum(adj[v]), -adj[v][v], v))
    )
    perm: list[int | None] = [None] * m
    used: set[int] = set()
    auts: list[tuple[int, ...]] = []

    def visit(depth: int) -> None:
        if depth == m:
            auts.append(tuple(val for val in perm if val is not None))
            return
        v = search_order[depth]
        for cand in candidates_by_vertex[v]:
            if cand in used:
                continue
            for assigned_v, assigned_cand in enumerate(perm):
                if assigned_cand is not None and adj[cand][assigned_cand] != adj[v][assigned_v]:
                    break
            else:
                perm[v] = cand
                used.add(cand)
                visit(depth + 1)
                used.remove(cand)
                perm[v] = None

    visit(0)
    return tuple(sorted(auts))


@lru_cache(maxsize=None)
def canonical_internal_adj(
    m: int,
    loops: tuple[int, ...],
    off_diag: tuple[int, ...],
) -> tuple[tuple[int, ...], ...]:
    """Compute canonical lexicographically minimal matrix under S_m via branch-and-bound."""
    adj = to_matrix(m, loops, off_diag)
    row_keys = tuple((adj[v][v], tuple(sorted(adj[v])), sum(adj[v]), v) for v in range(m))
    prefix: list[int] = []
    remaining: set[int] = set(range(m))
    remaining_mask = (1 << m) - 1
    tail_cache: dict[tuple[int, int], tuple[int, ...]] = {}
    best_seed = tuple(sorted(range(m), key=lambda v: row_keys[v]))
    best = _permute_adj(adj, best_seed)

    def sorted_tail(row_vertex: int, mask: int) -> tuple[int, ...]:
        key = (row_vertex, mask)
        cached = tail_cache.get(key)
        if cached is not None:
            return cached
        tail = tuple(sorted(adj[row_vertex][col] for col in range(m) if mask & (1 << col)))
        tail_cache[key] = tail
        return tail

    def lower_bound() -> tuple[tuple[int, ...], ...]:
        rows = [
            tuple(adj[rv][cv] for cv in prefix) + sorted_tail(rv, remaining_mask)
            for rv in prefix
        ]
        rows.extend((0,) * m for _ in range(m - len(prefix)))
        return tuple(rows)

    def visit() -> None:
        nonlocal best, remaining_mask
        if lower_bound() >= best:
            return
        if not remaining:
            cand = _permute_adj(adj, tuple(prefix))
            if cand < best:
                best = cand
            return
        ordered = sorted(remaining, key=lambda v: ([adj[pr][v] for pr in prefix], row_keys[v]))
        for v in ordered:
            prefix.append(v)
            remaining.remove(v)
            remaining_mask ^= 1 << v
            visit()
            remaining_mask ^= 1 << v
            remaining.add(v)
            prefix.pop()

    visit()
    return best


def canonical_ext(ext: tuple[int, ...], auts: tuple[tuple[int, ...], ...]) -> tuple[int, ...]:
    return min(tuple(ext[perm[k]] for k in range(len(ext))) for perm in auts)


def iter_loop_orbit_representatives(loop_total: int, m: int, off_diag: tuple[int, ...]):
    auts = adjacency_automorphisms(to_matrix(m, (0,) * m, off_diag))
    seen: set[tuple[int, ...]] = set()
    for loops in weak_compositions(loop_total, m):
        canon = canonical_ext(loops, auts)
        if canon not in seen:
            seen.add(canon)
            yield canon


def iter_connected_offdiags_rank_shard(m: int, edge_total: int, shard_index: int, shard_count: int):
    if m == 1:
        if edge_total == 0 and shard_index == 0:
            yield ()
        return
    if edge_total == m - 1:
        start_rank, stop_rank = rank_range_for_shard(prufer_tree_count(m), shard_index, shard_count)
        for rank in range(start_rank, stop_rank):
            yield tree_offdiag_from_prufer(m, prufer_sequence_by_rank(m, rank))
        return

    num_off = m * (m - 1) // 2
    for support_size in range(m - 1, min(edge_total, num_off) + 1):
        supp_count = combination_count(num_off, support_size)
        comp_count = positive_composition_count(edge_total, support_size)
        start_rank, stop_rank = rank_range_for_shard(supp_count * comp_count, shard_index, shard_count)
        if start_rank == stop_rank:
            continue
        first_supp = start_rank // comp_count
        last_supp = (stop_rank - 1) // comp_count
        for supp_rank in range(first_supp, last_supp + 1):
            c_start = start_rank % comp_count if supp_rank == first_supp else 0
            c_stop = ((stop_rank - 1) % comp_count) + 1 if supp_rank == last_supp else comp_count
            support = combination_by_rank(num_off, support_size, supp_rank)
            if not _support_connected(m, support):
                continue
            for comp_rank in range(c_start, c_stop):
                mults = positive_composition_by_rank(edge_total, support_size, comp_rank)
                off_diag = [0] * num_off
                for idx, mu in zip(support, mults):
                    off_diag[idx] = mu
                yield tuple(off_diag)


def canonical_families_for_rank_shard(
    order: int,
    shard_index: int = 0,
    shard_count: int = 1,
) -> tuple[tuple[tuple[int, ...], ...], ...]:
    unique: set[tuple[tuple[int, ...], ...]] = set()
    for m in range(1, order + 2):
        if m == 1:
            if shard_index == 0:
                unique.add(((order,),))
            continue
        for edge_total in range(m - 1, order + 1):
            loop_total = order - edge_total
            for off_diag in iter_connected_offdiags_rank_shard(m, edge_total, shard_index, shard_count):
                loop_iter = (
                    iter_loop_orbit_representatives(loop_total, m, off_diag)
                    if loop_total >= 2
                    else weak_compositions(loop_total, m)
                )
                for loops in loop_iter:
                    unique.add(canonical_internal_adj(m, loops, off_diag))
    return tuple(sorted(unique, key=lambda adj: (len(adj), adj)))


@lru_cache(maxsize=None)
def canonical_internal_families(order: int) -> tuple[tuple[tuple[int, ...], ...], ...]:
    return canonical_families_for_rank_shard(order, 0, 1)


@lru_cache(maxsize=None)
def _internal_symmetry_divisor(adj: tuple[tuple[int, ...], ...]) -> int:
    m = len(adj)
    factor = 1
    for v in range(m):
        loops = adj[v][v]
        factor *= (2 ** loops) * factorial(loops)
    for u in range(m):
        for v in range(u + 1, m):
            factor *= factorial(adj[u][v])
    return factor


def rep_prefactor_and_degrees(i: int, rep: GraphRep) -> tuple[Fraction, tuple[int, ...]]:
    """Return exact symmetry factor s(Gamma) = i! / |Aut(Gamma)| and sorted vertex valences."""
    auts = adjacency_automorphisms(rep.adj)
    vert_aut_count = sum(
        1 for perm in auts if all(rep.ext[v] == rep.ext[perm[v]] for v in range(rep.m))
    )
    full_aut_size = vert_aut_count * _internal_symmetry_divisor(rep.adj)
    for count in rep.ext:
        full_aut_size *= factorial(count)
    symmetry_factor = Fraction(factorial(i), full_aut_size)
    degrees = tuple(sorted((rep.total_degree(v) for v in range(rep.m)), reverse=True))
    return symmetry_factor, degrees


def canonical_family_bucket(adj: tuple[tuple[int, ...], ...], bucket_count: int) -> int:
    encoded = ";".join(",".join(str(val) for val in row) for row in adj).encode("ascii")
    digest = hashlib.blake2b(encoded, digest_size=8).digest()
    return int.from_bytes(digest, "little") % bucket_count


def partition_canonical_families_weighted(
    i: int,
    families: tuple[tuple[tuple[int, ...], ...], ...],
    num_chunks: int,
) -> list[tuple[tuple[tuple[int, ...], ...], ...]]:
    bins: list[list[tuple[tuple[int, ...], ...]]] = [[] for _ in range(num_chunks)]
    loads = [0] * num_chunks
    ordered = sorted(
        families,
        key=lambda adj: (comb(i + len(adj) - 1, len(adj) - 1) * factorial(len(adj)), len(adj), adj),
        reverse=True,
    )
    for adj in ordered:
        idx = min(range(num_chunks), key=loads.__getitem__)
        bins[idx].append(adj)
        loads[idx] += comb(i + len(adj) - 1, len(adj) - 1) * factorial(len(adj))
    return [tuple(chunk) for chunk in bins if chunk]
