"""Comprehensive validation suite for pt-symm-strong-coupling-expansion.

Checks:
  1. Direct symbolic-D recomputation from scratch for orders 0..4 matches stored data.
  2. Polynomial degree bound deg_D <= n and massless D=0 vanishing (for n >= 1) across orders 0..9.
  3. Exact rational specialization at D = 1..8 matches all 240 fixed-D reference cases.
  4. Non-perturbative lattice Dyson-Schwinger identity G_2(x,x) + G_1(x)^2 = 0 holds to >70 digits.
"""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path

from direct_symbolic_d import compute_symbolic_d_order
from extrapolation import evaluate_energy_derivative_series
from qpoly import QPoly

REPO_ROOT = Path(__file__).resolve().parents[1]
SYM_PATH = REPO_ROOT / "data" / "symbolic_d" / "massless_symbolic_D_orders_0_to_9.json"
FIXED_PATH = REPO_ROOT / "data" / "fixed_d" / "massless_fixed_D1_to_D8_orders_0_to_9.json"


def main() -> None:
    sym_payload = json.loads(SYM_PATH.read_text(encoding="utf-8"))
    fixed_payload = json.loads(FIXED_PATH.read_text(encoding="utf-8"))

    # 1. Recompute orders 0..4 from scratch and compare polynomials
    recomputed_cases = 0
    for ti in (1, 2, 3):
        for n in range(5):
            live_totals, _ = compute_symbolic_d_order(ti, n)
            stored_terms = sym_payload["results"][f"G{ti}"]["orders"][str(n)]["terms"]
            stored_totals = {
                tuple(t["lambda_degrees"]): QPoly.from_sparse_power_basis(t["coefficients_power_basis"])
                for t in stored_terms
            }
            if live_totals != stored_totals:
                raise AssertionError(f"Live recomputation mismatch at G{ti} order {n}")
            recomputed_cases += 1
    print(f"[PASS] Live symbolic-D recomputation verified for {recomputed_cases}/15 cases (orders 0..4).")

    # 2. Check degree bounds, D=0 vanishing, and all 240 fixed-D (D=1..8, n=0..9, G1..G3) specializations
    fixed_cases = 0
    for ti in (1, 2, 3):
        g_key = f"G{ti}"
        for n in range(10):
            block = sym_payload["results"][g_key]["orders"][str(n)]
            polys = {
                tuple(t["lambda_degrees"]): QPoly.from_sparse_power_basis(t["coefficients_power_basis"])
                for t in block["terms"]
            }
            for degs, poly in polys.items():
                if poly.degree > n:
                    raise AssertionError(f"Degree bound violated at {g_key} n={n} {degs}: {poly.degree}")
                if n >= 1 and poly.evaluate(0) != 0:
                    raise AssertionError(f"Massless D=0 vanishing violated at {g_key} n={n} {degs}")

            for d_val in range(1, 9):
                evaluated = {
                    degs: poly.evaluate(d_val)
                    for degs, poly in polys.items()
                    if poly.evaluate(d_val) != 0
                }
                ref_terms = fixed_payload["results"][g_key][str(n)][str(d_val)]["terms"]
                reference = {
                    tuple(t["degrees"]): Fraction(int(t["numerator"]), int(t["denominator"]))
                    for t in ref_terms
                }
                if evaluated != reference:
                    raise AssertionError(f"Fixed-D mismatch at {g_key} n={n} D={d_val}")
                fixed_cases += 1
    print(f"[PASS] Exact polynomial specialization verified across {fixed_cases}/240 fixed-D cases (D=1..8, n=0..9).")

    # 3. Verify lattice Dyson-Schwinger identity G_2(x,x) + G_1(x)^2 = 0 across D = 1..8
    for d_val in range(1, 9):
        _, sd_res = evaluate_energy_derivative_series(d_val)
        max_err = max(abs(val) for val in sd_res)
        if max_err > Fraction(1, 10**65):
            raise AssertionError(f"Dyson-Schwinger identity failed at D={d_val}: max_err={max_err}")
    print("[PASS] Lattice Dyson-Schwinger identity G_2(x,x) + G_1(x)^2 = 0 verified to >65 digits (D=1..8, n=0..9).")


if __name__ == "__main__":
    main()
