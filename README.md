# Strong-Coupling Graphical Expansion in Arbitrary Dimension $D$

Automated strong-coupling graphical expansion for **massless 𝓟𝓣-symmetric $`i\phi^3`$ quantum field theory** on a $D$-dimensional hypercubic lattice, computing the connected coincident-point Green's functions $`G_1(x)`$, $`G_2(x,x)`$, and $`G_3(x,x,x)`$ at **arbitrary order $n$** and **arbitrary spacetime dimension $D$** with symbolic vertex numbers $`L_k`$. Companion code, documentation, and ninth-order expansion data for C. M. Bender, S. P. Klevansky, and M. Zhu, [*High-order strong-coupling analysis of $`i\phi^3`$ quantum field theory*](https://arxiv.org/abs/2612.48048) (arXiv:2612.48048, 2026), extending C. M. Bender and S. P. Klevansky, [*J. Phys. A: Math. Theor.* **59**, 20LT01 (2026)](https://doi.org/10.1088/1751-8121/ae6a4e).

## Documentation Guide

- **[Algebraic Formulation](docs/algebraic_formulation.md)**: Reformulation of the massless 𝒫𝒯-symmetric strong-coupling graphical rules as $(e, A)$ with pinned and unpinned vertices, discrete Laplacian, symmetry numbers, lattice sums, and exact Airy vertex recursion.
- **[Automated Algorithm](docs/algorithm.md)**: Two-stage dimension-independent pipeline combining connected vacuum-graph enumeration and branch-and-bound canonicalization (Stage I) with direct symbolic-$`D`$ displacement reduction, unpinned vertex elimination, and set-partition axis counting (Stage II), plus reference graph counts through $n = 9$.
- **[Source Code Reference](src/README.md)**: Python 3.10+ module map, entry points, and local usage with zero external dependencies.
- **[Expansion Data and Notation](data/README.md)**: Precomputed massless expansions of $`G_1, G_2, G_3`$ through ninth order ($`n = 0, \dots, 9`$) for arbitrary $D$ and fixed $`D = 1, \dots, 8`$, notation dictionary, and JSON schemas.
- **[Distributed Execution on SLURM](slurm/README.md)**: Combinatorial rank-sharding, heavy-first cost-weighted chunking, lock-free dynamic work-stealing, and cluster batch scripts.

## Repository Structure

```text
pt-symm-strong-coupling-expansion/
├── docs/
│   ├── algebraic_formulation.md   # Lattice model, (e, A) encoding, and exact equations
│   └── algorithm.md               # Stage I & II algorithms, worked checks, reference counts
├── src/
│   ├── README.md                  # Module API map and local execution guide
│   ├── graph_enumeration.py       # Stage I: vacuum-graph enumeration, canonicalization, symmetry numbers
│   ├── direct_symbolic_d.py       # Stage II: symbolic displacement reduction and set-partition counting
│   ├── qpoly.py                   # Exact univariate rational polynomials in D
│   ├── hpc_shardlog_runner.py     # Multi-node SLURM cache builder and dynamic shard-log driver
│   ├── validate_all.py            # Validation suite (live n=0..4, 240 fixed-D checks, DS identity)
│   └── extrapolation.py           # Optional helper to evaluate Airy cumulants L_k
├── data/
│   ├── README.md                  # Notation dictionary, JSON schemas, loading snippets
│   ├── symbolic_d/                # Arbitrary-D expansions through 9th order
│   ├── fixed_d/                   # Fixed D = 1..8 expansions through 9th order
│   ├── mathematica/               # Arbitrary-D and fixed-D Wolfram Language files
│   └── tex/                       # Fixed D = 1..8 LaTeX files
└── slurm/
    ├── README.md                  # Parallelization design and SLURM job commands
    ├── build_family_cache_cpu.sbatch
    └── run_direct_symbolic_shardlog_cpu.sbatch
```

## Quickstart

Requires only the Python 3.10+ standard library. Run the validation suite from the repository root:

```bash
python3 src/validate_all.py
```

Compute a symbolic-$`D`$ expansion coefficient directly in Python, for example $`G_3^{(1)}(D; \{L_k\})`$:

```bash
PYTHONPATH=src python3 - <<'PY'
from direct_symbolic_d import compute_symbolic_d_order

terms, meta = compute_symbolic_d_order(target_i=3, order=1)
for degrees, poly in sorted(terms.items()):
    print(f"L_{degrees}: power_basis={poly.to_sparse_power_basis()}, at D=3 -> {poly.evaluate(3)}")
PY
```

## Citation

If you use this code, documentation, or expansion data in your work, please cite both our paper and the original strong-coupling graphical formalism paper by Bender and Klevansky:

```bibtex
@article{bender2026high,
  title={High-order strong-coupling analysis of $i\phi^3$ quantum field theory},
  author={Bender, Carl M. and Klevansky, S. P. and Zhu, Minhui},
  journal={arXiv preprint arXiv:2612.48048},
  year={2026}
}

@article{bender2026strong,
  title={Strong-coupling series for $\mathcal{PT}$-symmetric quantum field theory},
  author={Bender, Carl M. and Klevansky, S. P.},
  journal={Journal of Physics A: Mathematical and Theoretical},
  volume={59},
  number={20},
  pages={20LT01},
  year={2026},
  publisher={IOP Publishing}
}
```
