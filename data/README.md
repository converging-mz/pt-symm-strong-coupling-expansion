# Expansion Data and Notation

The files in `data/` store the precomputed massless ($m = 0$) strong-coupling expansions of the connected coincident-point Green's functions $G_1(x)$, $G_2(x,x)$, and $G_3(x,x,x)$ through ninth order ($n = 0, \dots, 9$ internal lines).

## Contents

- Arbitrary spacetime dimension $D$:
  - [`symbolic_d/massless_symbolic_D_orders_0_to_9.json`](symbolic_d/massless_symbolic_D_orders_0_to_9.json)
  - [`mathematica/massless_symbolic_d_up_to_9th_order.wl`](mathematica/massless_symbolic_d_up_to_9th_order.wl)
- Fixed dimensions $D = 1, \dots, 8$:
  - [`fixed_d/massless_fixed_D1_to_D8_orders_0_to_9.json`](fixed_d/massless_fixed_D1_to_D8_orders_0_to_9.json)
  - [`mathematica/fixed_d/`](mathematica/fixed_d/)
  - [`tex/`](tex/)

## Notation Dictionary

On a $D$-dimensional hypercubic lattice of spacing $a$ and coupling $g$, the expansions follow the conventions of C. M. Bender, S. P. Klevansky, and M. Zhu ([arXiv:2612.48048](https://arxiv.org/abs/2612.48048), 2026):

$$G_j(x, \dots, x) = z^j \sum_{n=0}^{9} G_j^{(n)}\bigl(D; \{L_k\}\bigr)\,\xi_D^n + \mathcal{O}(\xi_D^{10}), \qquad j \in \{1, 2, 3\},$$

where $G_j^{(n)}(D; \{L_k\})$ is a polynomial in $D$ of degree at most $n$ whose coefficients are rational linear combinations of products of dimensionless vertex numbers $L_k$. Substituting $G_1$, $G_2$, and $G_3$ into Eq. (3) of the paper, $3\,dE/dg = i\,[G_1^3 + 3G_1 G_2 + G_3]$, produces the ground-state energy derivative series in Eq. (13), $3g\,dE/dg = a^{-D}\sum_{n=0}^{9} c_n(D)\,\xi_D^n + \mathcal{O}(\xi_D^{10})$.

| File symbol | Paper symbol and meaning |
| --- | --- |
| `d` in `.wl` files | Spacetime dimension $D$, written lowercase to avoid Mathematica's built-in derivative `D[...]`. |
| `x` in `.wl` and `.tex` files | Dimensionless lattice expansion parameter $\xi_D = g^{-2/3}a^{-(6-D)/3}$, written $\xi$ at $D = 1$. |
| `z` in `.wl` and `.tex` files | External-line prefactor $-g^{-1/3}a^{-D/3}$. |
| `lambda[k]` in `.wl`, $\lambda_k$ in `.tex` | Dimensionless vertex number $L_k$ of Eq. (6). The full dimensionful vertex in Eq. (8) is $\lambda_k = g^{-k/3}a^{D(2k/3-1)}L_k$; the factors of $g$ and $a$ have already been absorbed into $z^j$ and $\xi_D^n$. |

## JSON Schema

- **`symbolic_d/massless_symbolic_D_orders_0_to_9.json`**:
  - `canonical_internal_family_counts`: map from order $n \in \{0,\dots,9\}$ to unlabeled vacuum-graph count $F(n)$.
  - `results["G{j}"]["orders"]["{n}"]`: graph counts and `terms`, storing $G_j^{(n)}(D; \{L_k\})$ without $z^j \xi_D^n$. Each term contains `lambda_degrees`, where `[3, 2]` denotes $L_3 L_2$, and `coefficients_power_basis`, a sparse list of `{"power": p, "num": a, "den": b}` entries representing $\sum_p (a/b)\,D^p$.
- **`fixed_d/massless_fixed_D1_to_D8_orders_0_to_9.json`**:
  - `results["G{j}"]["{n}"]["{D}"]["terms"]`: list of `{"degrees": [...], "numerator": a, "denominator": b}` entries giving the exact rational coefficient of each $L_k$ product at $D \in \{1,\dots,8\}$.

## Loading Examples

Mathematica:

```mathematica
Get["data/mathematica/massless_symbolic_d_up_to_9th_order.wl"];
G1Coefficients[[4]]          (* G1^(3)(D; {L_k}) as a polynomial in d *)
G1 /. d -> 1                 (* Full expansion through order 9 with powers of x and z *)
```

Python:

```bash
PYTHONPATH=src python3 - <<'PY'
import json
from qpoly import QPoly

data = json.loads(open("data/symbolic_d/massless_symbolic_D_orders_0_to_9.json").read())
for term in data["results"]["G1"]["orders"]["2"]["terms"]:
    poly = QPoly.from_sparse_power_basis(term["coefficients_power_basis"])
    print(term["lambda_degrees"], poly.to_sparse_power_basis())
PY
```

[Overview](../README.md) | [Algebraic Formulation](../docs/algebraic_formulation.md) | [Automated Algorithm](../docs/algorithm.md) | [Source Code Reference](../src/README.md) | [Distributed Execution](../slurm/README.md)
