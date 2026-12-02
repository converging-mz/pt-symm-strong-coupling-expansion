"""Stage 2: Direct Symbolic-D Lattice Contraction via Reduced-MRV & Set Partitions.

Computes massless strong-coupling coefficients G_i^(n)(D) directly as exact polynomials
in spacetime dimension D over Q, without fixing D or instantiating Z^D lattice coordinates:
  1. Caches lattice polynomials by shape (internal adjacency A, pinned-vertex mask).
  2. Represents internal edge powers K_D(u,v)^mu as symbolic pair-offset sums:
     (-2D)^mu at zero offset + two abstract unit-step displacements (+1) and (-1).
  3. Eliminates unpinned degree-1 vertices (offset summation; kills 83%-92% of graphs
     whose 1-bridge leaf factor sums to zero) and unpinned degree-2 vertices (convolution).
  4. Evaluates the residual core by propagating potentials from externally pinned vertices,
     collecting cycle/pinning constraints, and summing falling factorials (D)_r over valid
     set partitions Pi_k of abstract step variables.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache

from graph_enumeration import (
    GraphRep,
    adjacency_automorphisms,
    canonical_ext,
    canonical_internal_families,
    rep_prefactor_and_degrees,
    weak_compositions,
)
from qpoly import QPoly


@dataclass(frozen=True)
class SymbolicOffsetTerm:
    scalar: QPoly
    offset: tuple[int, ...]
    constraints: tuple[tuple[int, ...], ...] = ()

    @property
    def variable_count(self) -> int:
        return len(self.offset)


def _zero_vec(length: int) -> tuple[int, ...]:
    return (0,) * length


def _add_vec(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(x + y for x, y in zip(a, b))


def _sub_vec(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(x - y for x, y in zip(a, b))


def _neg_vec(a: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(-x for x in a)


def _pad_left(vec: tuple[int, ...], right_count: int) -> tuple[int, ...]:
    return vec + _zero_vec(right_count)


def _pad_right(vec: tuple[int, ...], left_count: int) -> tuple[int, ...]:
    return _zero_vec(left_count) + vec


def normalize_equations(equations: list[tuple[int, ...]]) -> tuple[tuple[int, ...], ...]:
    cleaned: set[tuple[int, ...]] = set()
    for eq in equations:
        if not any(eq):
            continue
        first_nz = next(entry for entry in eq if entry != 0)
        if first_nz < 0:
            eq = _neg_vec(eq)
        cleaned.add(eq)
    return tuple(sorted(cleaned))


@lru_cache(maxsize=None)
def set_partitions(size: int) -> tuple[tuple[tuple[int, ...], ...], ...]:
    """Enumerate all set partitions of {0, ..., size - 1}."""
    if size == 0:
        return ((),)
    out: list[tuple[tuple[int, ...], ...]] = []
    blocks: list[list[int]] = []

    def visit(next_val: int) -> None:
        if next_val == size:
            out.append(tuple(tuple(b) for b in blocks))
            return
        for b in blocks:
            b.append(next_val)
            visit(next_val + 1)
            b.pop()
        blocks.append([next_val])
        visit(next_val + 1)
        blocks.pop()

    visit(0)
    return tuple(out)


@lru_cache(maxsize=None)
def partition_count_polynomial(
    variable_count: int,
    equations: tuple[tuple[int, ...], ...],
) -> QPoly:
    """Count valid axis assignments via set partitions and falling factorials (D)_r."""
    total = QPoly.zero()
    for partition in set_partitions(variable_count):
        for eq in equations:
            if any(sum(eq[idx] for idx in block) != 0 for block in partition):
                break
        else:
            total = total + QPoly.falling_factorial(len(partition))
    return total


def _combine_constraints(
    left_c: tuple[tuple[int, ...], ...],
    left_n: int,
    right_c: tuple[tuple[int, ...], ...],
    right_n: int,
    extra: tuple[tuple[int, ...], ...] = (),
) -> tuple[tuple[int, ...], ...]:
    eqs: list[tuple[int, ...]] = []
    eqs.extend(_pad_left(eq, right_n) for eq in left_c)
    eqs.extend(_pad_right(eq, left_n) for eq in right_c)
    eqs.extend(extra)
    return normalize_equations(eqs)


def canonicalize_terms(terms: list[SymbolicOffsetTerm]) -> tuple[SymbolicOffsetTerm, ...]:
    grouped: dict[tuple[tuple[int, ...], tuple[tuple[int, ...], ...]], QPoly] = defaultdict(QPoly.zero)
    for term in terms:
        if term.scalar.is_zero:
            continue
        constraints = normalize_equations(list(term.constraints))
        grouped[(term.offset, constraints)] = grouped[(term.offset, constraints)] + term.scalar

    cleaned = [
        SymbolicOffsetTerm(scalar, offset, constraints)
        for (offset, constraints), scalar in grouped.items()
        if not scalar.is_zero
    ]
    return tuple(sorted(cleaned, key=lambda t: (len(t.offset), t.offset, t.constraints)))


@lru_cache(maxsize=None)
def initial_factor_terms(mult: int) -> tuple[SymbolicOffsetTerm, ...]:
    """K_D(u,v)^mult = (-2D)^mult delta_{u,v} + sum_{mu, +- } delta_{u +- e_mu, v}."""
    terms = [
        SymbolicOffsetTerm(QPoly.monomial(mult, (-2) ** mult), ()),
        SymbolicOffsetTerm(QPoly.one(), (1,)),
        SymbolicOffsetTerm(QPoly.one(), (-1,)),
    ]
    return canonicalize_terms(terms)


def _negate_term(term: SymbolicOffsetTerm) -> SymbolicOffsetTerm:
    return SymbolicOffsetTerm(term.scalar, _neg_vec(term.offset), term.constraints)


def _convolve_terms(left: SymbolicOffsetTerm, right: SymbolicOffsetTerm) -> SymbolicOffsetTerm:
    ln, rn = left.variable_count, right.variable_count
    offset = _add_vec(_pad_left(left.offset, rn), _pad_right(right.offset, ln))
    constraints = _combine_constraints(left.constraints, ln, right.constraints, rn)
    return SymbolicOffsetTerm(left.scalar * right.scalar, offset, constraints)


def _merge_terms_pointwise(left: SymbolicOffsetTerm, right: SymbolicOffsetTerm) -> SymbolicOffsetTerm:
    ln, rn = left.variable_count, right.variable_count
    lo = _pad_left(left.offset, rn)
    ro = _pad_right(right.offset, ln)
    constraints = _combine_constraints(
        left.constraints, ln, right.constraints, rn, extra=(_sub_vec(lo, ro),)
    )
    return SymbolicOffsetTerm(left.scalar * right.scalar, lo, constraints)


@lru_cache(maxsize=None)
def lattice_polynomial_for_shape(
    adj: tuple[tuple[int, ...], ...],
    pinned: tuple[bool, ...],
) -> QPoly:
    """Evaluate exact lattice polynomial in Q[D] for (internal_adj, pinned_vertices)."""
    rep = GraphRep(tuple(1 if p else 0 for p in pinned), adj)
    active_vertices = set(range(rep.m))
    factors: dict[tuple[int, int], tuple[SymbolicOffsetTerm, ...]] = {}
    adjacent: dict[int, set[int]] = {v: set() for v in range(rep.m)}
    global_factor = QPoly.one()

    for v in range(rep.m):
        loops = rep.loops(v)
        if loops:
            global_factor = global_factor * QPoly.monomial(loops, (-2) ** loops)

    def fkey(u: int, v: int) -> tuple[int, int]:
        return (u, v) if u < v else (v, u)

    def set_factor(u: int, v: int, terms: tuple[SymbolicOffsetTerm, ...]) -> bool:
        key = fkey(u, v)
        if terms:
            factors[key] = terms
            adjacent[u].add(v)
            adjacent[v].add(u)
            return True
        factors.pop(key, None)
        adjacent[u].discard(v)
        adjacent[v].discard(u)
        return False

    def remove_incident(v: int) -> None:
        for other in tuple(adjacent[v]):
            factors.pop(fkey(v, other), None)
            adjacent[v].discard(other)
            adjacent[other].discard(v)

    def oriented_terms(u: int, v: int) -> tuple[SymbolicOffsetTerm, ...]:
        terms = factors[fkey(u, v)]
        return terms if u < v else tuple(_negate_term(t) for t in terms)

    def merge_pair_factor(u: int, v: int, terms: tuple[SymbolicOffsetTerm, ...]) -> bool:
        if u > v:
            u, v = v, u
            terms = tuple(_negate_term(t) for t in terms)
        existing = factors.get((u, v))
        if existing is not None:
            terms = canonicalize_terms(
                [_merge_terms_pointwise(et, nt) for et in existing for nt in terms]
            )
        return set_factor(u, v, terms)

    for u in range(rep.m):
        for v in range(u + 1, rep.m):
            mult = rep.edge_mult(u, v)
            if mult:
                set_factor(u, v, initial_factor_terms(mult))

    # Exact degree-1 and degree-2 unpinned vertex elimination (reduced_mrv)
    while True:
        candidates: list[tuple[int, int, int, int, tuple[int, ...]]] = []
        for v in active_vertices:
            if pinned[v]:
                continue
            nbrs = tuple(adjacent[v])
            deg = len(nbrs)
            if deg == 1:
                candidates.append((1, len(factors[fkey(v, nbrs[0])]), rep.internal_degree(v), v, nbrs))
            elif deg == 2:
                s1 = len(factors[fkey(v, nbrs[0])])
                s2 = len(factors[fkey(v, nbrs[1])])
                candidates.append((2, s1 * s2, rep.internal_degree(v), v, nbrs))

        if not candidates:
            break

        deg, _, _, v, nbrs = min(candidates)
        if deg == 1:
            leaf_sum = QPoly.zero()
            for term in oriented_terms(v, nbrs[0]):
                leaf_sum = leaf_sum + term.scalar * partition_count_polynomial(
                    term.variable_count, term.constraints
                )
            global_factor = global_factor * leaf_sum
            if global_factor.is_zero:
                return QPoly.zero()
            remove_incident(v)
            active_vertices.remove(v)
        else:
            u_left, u_right = nbrs
            convolved = canonicalize_terms(
                [
                    _convolve_terms(lt, rt)
                    for lt in oriented_terms(u_left, v)
                    for rt in oriented_terms(v, u_right)
                ]
            )
            remove_incident(v)
            active_vertices.remove(v)
            if not merge_pair_factor(u_left, u_right, convolved):
                return QPoly.zero()

    if not factors:
        return global_factor

    factor_items = tuple(sorted(factors.items()))
    core_total = QPoly.zero()

    def visit_factor(
        idx: int,
        var_count: int,
        scalar: QPoly,
        constraints: tuple[tuple[int, ...], ...],
        selected: list[tuple[int, int, tuple[int, ...]]],
    ) -> None:
        nonlocal core_total
        if idx == len(factor_items):
            pinned_verts = [v for v in active_vertices if pinned[v]]
            origin = _zero_vec(var_count)
            potentials: dict[int, tuple[int, ...]] = {v: origin for v in pinned_verts}
            queue = list(pinned_verts)
            adj_offsets: dict[int, list[tuple[int, tuple[int, ...]]]] = {v: [] for v in active_vertices}
            for u, v, off in selected:
                padded = _pad_left(off, var_count - len(off))
                adj_offsets[u].append((v, padded))
                adj_offsets[v].append((u, _neg_vec(padded)))

            equations = list(constraints)
            while queue:
                curr = queue.pop()
                base = potentials[curr]
                for nbr, off in adj_offsets[curr]:
                    proposed = _add_vec(base, off)
                    existing = potentials.get(nbr)
                    if existing is None:
                        potentials[nbr] = proposed
                        queue.append(nbr)
                    else:
                        equations.append(_sub_vec(proposed, existing))

            axis_poly = partition_count_polynomial(var_count, normalize_equations(equations))
            if not axis_poly.is_zero:
                core_total = core_total + scalar * axis_poly
            return

        (u, v), terms = factor_items[idx]
        for term in terms:
            tc = term.variable_count
            padded_prev = tuple(_pad_left(eq, tc) for eq in constraints)
            padded_curr = tuple(_pad_right(eq, var_count) for eq in term.constraints)
            selected.append((u, v, _pad_right(term.offset, var_count)))
            visit_factor(
                idx + 1,
                var_count + tc,
                scalar * term.scalar,
                normalize_equations(list(padded_prev + padded_curr)),
                selected,
            )
            selected.pop()

    visit_factor(0, 0, QPoly.one(), (), [])
    return global_factor * core_total


def evaluate_families_symbolic_d(
    target_i: int,
    families: tuple[tuple[tuple[int, ...], ...], ...],
) -> tuple[dict[tuple[int, ...], QPoly], dict[str, int]]:
    totals: dict[tuple[int, ...], QPoly] = defaultdict(QPoly.zero)
    graph_count = 0
    nonzero_graph_count = 0
    shapes: set[tuple[tuple[tuple[int, ...], ...], tuple[bool, ...]]] = set()

    for adj in families:
        auts = adjacency_automorphisms(adj)
        exts = {canonical_ext(ext, auts) for ext in weak_compositions(target_i, len(adj))}
        for ext in exts:
            rep = GraphRep(ext, adj)
            prefactor, degrees = rep_prefactor_and_degrees(target_i, rep)
            pinned = tuple(c > 0 for c in ext)
            shapes.add((adj, pinned))
            graph_count += 1
            lat_poly = lattice_polynomial_for_shape(adj, pinned)
            if not lat_poly.is_zero:
                nonzero_graph_count += 1
                totals[degrees] = totals[degrees] + (lat_poly * prefactor)

    cleaned = {deg: poly for deg, poly in totals.items() if not poly.is_zero}
    meta = {
        "graph_count": graph_count,
        "nonzero_graph_count": nonzero_graph_count,
        "lattice_shape_count": len(shapes),
        "term_count": len(cleaned),
        "max_polynomial_degree": max((p.degree for p in cleaned.values()), default=0),
    }
    return cleaned, meta


def compute_symbolic_d_order(target_i: int, order: int) -> tuple[dict[tuple[int, ...], QPoly], dict[str, int]]:
    return evaluate_families_symbolic_d(target_i, canonical_internal_families(order))
