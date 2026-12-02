"""Numerical evaluation & continuum-limit extrapolation (Bender-Boettcher, Shanks, Richardson).

Evaluates the Airy one-site vertex constants L_n via the exact Riccati recursion
    W''(J) + (W'(J))^2 = i J,   W(J) = log Z(0) + sum_{n>=1} L_n J^n / n!,
substitutes them into the symbolic-D 9th-order expansions of G_1, G_2, G_3, and performs
the lattice continuum limit a -> 0 (x -> +infinity for D < 6).
"""

from __future__ import annotations

from decimal import Decimal, getcontext
from fractions import Fraction
import json
from math import comb
from pathlib import Path

getcontext().prec = 90

REPO_ROOT = Path(__file__).resolve().parents[1]
SYMBOLIC_DATA = REPO_ROOT / "data" / "symbolic_d" / "massless_symbolic_D_orders_0_to_9.json"


def high_prec_gamma_one_third() -> tuple[Decimal, Decimal]:
    def atan_inv(inv_x: int) -> Decimal:
        ix = Decimal(inv_x)
        term = Decimal(1) / ix
        total = term
        x2 = ix * ix
        k = 1
        while True:
            term = -term / x2
            add = term / Decimal(2 * k + 1)
            if abs(add) < Decimal("1e-86"):
                break
            total += add
            k += 1
        return total

    pi = Decimal(4) * (Decimal(4) * atan_inv(5) - atan_inv(239))
    bernoulli = {
        2: Fraction(1, 6),
        4: Fraction(-1, 30),
        6: Fraction(1, 42),
        8: Fraction(-1, 30),
        10: Fraction(5, 66),
        12: Fraction(-691, 2730),
        14: Fraction(7, 6),
        16: Fraction(-3617, 510),
        18: Fraction(43867, 798),
        20: Fraction(-174611, 330),
        22: Fraction(854513, 138),
    }
    shift_n = 80
    x = Decimal(1) / Decimal(3) + Decimal(shift_n)
    ln_g = (x - Decimal("0.5")) * x.ln() - x + (Decimal(2) * pi).ln() / Decimal(2)
    for m, bm in bernoulli.items():
        ln_g += (Decimal(bm.numerator) / (Decimal(bm.denominator) * Decimal(m * (m - 1)))) / (x ** (m - 1))
    prod = Decimal(1)
    for k in range(shift_n):
        prod *= Decimal(1) / Decimal(3) + Decimal(k)
    return ln_g.exp() / prod, pi


def airy_real_cumulants(max_n: int = 22) -> dict[int, Decimal]:
    """Return R_n such that L_n = i^n R_n in Bender & Klevansky (2026) Eq. (6)."""
    g13, pi = high_prec_gamma_one_third()
    r: dict[int, Decimal] = {
        1: Decimal(2) * pi / (Decimal(3) ** (Decimal(1) / Decimal(6))) / (g13 ** 2)
    }
    for k in range(max_n - 1):
        conv = sum(Decimal(comb(k, m)) * r[m + 1] * r[k - m + 1] for m in range(k + 1))
        r[k + 2] = (-Decimal(1) - conv) if k == 1 else (-conv)
    return r


def evaluate_energy_derivative_series(d_value: str | float | int) -> tuple[list[Decimal], list[Decimal]]:
    """Return (3g dE0/dg coefficients c_0..9, Schwinger-Dyson residual G2 + G1^2 at orders 0..9)."""
    payload = json.loads(SYMBOLIC_DATA.read_text(encoding="utf-8"))
    r = airy_real_cumulants(23)
    d_dec = Decimal(str(d_value))
    g_real: dict[int, list[Decimal]] = {1: [], 2: [], 3: []}

    for idx in (1, 2, 3):
        orders = payload["results"][f"G{idx}"]["orders"]
        for n in range(10):
            total = Decimal(0)
            for term in orders[str(n)]["terms"]:
                poly_val = sum(
                    (Decimal(c["num"]) / Decimal(c["den"])) * (d_dec ** int(c["power"]))
                    for c in term["coefficients_power_basis"]
                )
                mon_val = Decimal(1)
                for deg in term["lambda_degrees"]:
                    mon_val *= r[int(deg)]
                total += poly_val * mon_val
            g_real[idx].append(((-1) ** n) * total)

    g1, g2, g3 = g_real[1], g_real[2], g_real[3]
    sd_residual = [-(g2[n] + sum(g1[a] * g1[n - a] for a in range(n + 1))) for n in range(10)]
    energy_coeffs = []
    for n in range(10):
        g1_cube = sum(
            g1[a] * g1[b] * g1[n - a - b]
            for a in range(n + 1)
            for b in range(n + 1 - a)
        )
        g1_g2 = sum(g1[a] * g2[n - a] for a in range(n + 1))
        energy_coeffs.append(-(g1_cube + Decimal(3) * g1_g2 + g3[n]))
    return energy_coeffs, sd_residual


def bender_boettcher_approximants(coeffs: list[Decimal], beta: Decimal) -> list[Decimal | None]:
    max_n = len(coeffs) - 1
    out: list[Decimal | None] = []
    for n in range(1, max_n + 1):
        alpha = -Decimal(n) / beta
        q = [Decimal(0)] * (n + 1)
        q[0] = Decimal(1)
        for k in range(1, n + 1):
            q[k] = sum((alpha * Decimal(j) - Decimal(k - j)) * coeffs[j] * q[k - j] for j in range(1, k + 1)) / Decimal(k)
        out.append((q[n] ** (-beta / Decimal(n))) if q[n] > 0 else None)
    return out


if __name__ == "__main__":
    e1, sd1 = evaluate_energy_derivative_series(1)
    approx = bender_boettcher_approximants(e1, Decimal(3) / Decimal(5))
    print("D = 1 Bender-Boettcher approximants to dE0/dg (g = 1):")
    for idx, val in enumerate(approx, start=1):
        if val is not None:
            print(f"  N = {idx}: {float(val / Decimal(3)):.8f}")
