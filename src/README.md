# Source Code Reference

All modules in `src/` use only the Python 3.10+ standard library. For the mathematical formulation and algorithmic details behind these modules, see [docs/algebraic_formulation.md](../docs/algebraic_formulation.md) and [docs/algorithm.md](../docs/algorithm.md).

## Module Map

| Module | Key Entry Points | Purpose |
| --- | --- | --- |
| [`graph_enumeration.py`](graph_enumeration.py) | `canonical_internal_families`, `canonical_families_for_rank_shard`, `canonical_internal_adj`, `adjacency_automorphisms`, `rep_prefactor_and_degrees`, `partition_canonical_families_weighted` | Stage I: connected vacuum-graph generation, branch-and-bound canonicalization, external-line orbits, exact symmetry numbers, combinatorial rank-sharding, and heavy-first weighted chunking. |
| [`direct_symbolic_d.py`](direct_symbolic_d.py) | `compute_symbolic_d_order`, `evaluate_families_symbolic_d`, `lattice_polynomial_for_shape`, `partition_count_polynomial` | Stage II: symbolic displacement algebra, unpinned 1- and 2-neighbor vertex elimination, and set-partition axis counting in $\mathbb{Q}[D]$. |
| [`qpoly.py`](qpoly.py) | `QPoly`, `QPoly.falling_factorial`, `QPoly.evaluate`, `QPoly.to_sparse_power_basis`, `QPoly.from_sparse_power_basis` | Immutable exact univariate rational polynomials over $\mathbb{Q}[D]$ built on `fractions.Fraction`. |
| [`hpc_shardlog_runner.py`](hpc_shardlog_runner.py) | `build-cache`, `prepare-chunks`, `run-worker`, `merge-shards` | Four-stage distributed SLURM CLI; see [slurm/README.md](../slurm/README.md). |
| [`validate_all.py`](validate_all.py) | `main` | End-to-end verification: live recomputation for $`n = 0 \dots 4`$, degree bounds and $D = 0$ vanishing for $`n = 0 \dots 9`$, all $240$ fixed-$`D`$ specializations for $`D = 1 \dots 8`$, and the massless Dyson-Schwinger identity $`G_2(x,x) + G_1(x)^2 = 0`$. |
| [`extrapolation.py`](extrapolation.py) | `airy_real_cumulants`, `evaluate_energy_derivative_series` | Optional helper to compute the Airy cumulants $`L_k`$ via the Riccati recursion and substitute them into the stored symbolic-$`D`$ expansions. |

## Local Usage

Compute an exact symbolic-$`D`$ expansion coefficient from the repository root (`target_i` is $`j \in \{1, 2, 3\}`$ and `order` is the internal-line count $n$):

```bash
PYTHONPATH=src python3 - <<'PY'
from direct_symbolic_d import compute_symbolic_d_order

terms, meta = compute_symbolic_d_order(target_i=1, order=3)
print("Summary:", meta)
for degrees, poly in sorted(terms.items()):
    print(degrees, poly.to_sparse_power_basis())
PY
```

Run the full validation suite:

```bash
python3 src/validate_all.py
```

[Overview](../README.md) | [Algebraic Formulation](../docs/algebraic_formulation.md) | [Automated Algorithm](../docs/algorithm.md) | [Distributed Execution](../slurm/README.md)
