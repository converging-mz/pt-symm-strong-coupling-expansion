"""Exact univariate rational polynomials over Q[D] using Python's standard library."""

from __future__ import annotations

from fractions import Fraction


class QPoly:
    """Immutable univariate polynomial over Q in ascending power basis."""

    __slots__ = ("_coeffs",)

    def __init__(self, coeffs: tuple[Fraction, ...] = ()) -> None:
        end = len(coeffs)
        while end > 0 and coeffs[end - 1] == 0:
            end -= 1
        self._coeffs = coeffs[:end]

    @classmethod
    def zero(cls) -> "QPoly":
        return _ZERO

    @classmethod
    def one(cls) -> "QPoly":
        return _ONE

    @classmethod
    def const(cls, value: int | Fraction) -> "QPoly":
        frac = value if isinstance(value, Fraction) else Fraction(value)
        return cls((frac,)) if frac != 0 else _ZERO

    @classmethod
    def monomial(cls, power: int, coeff: int | Fraction = 1) -> "QPoly":
        frac = coeff if isinstance(coeff, Fraction) else Fraction(coeff)
        if frac == 0:
            return _ZERO
        return cls((Fraction(0),) * power + (frac,))

    @classmethod
    def falling_factorial(cls, rank: int) -> "QPoly":
        """Return (D)_rank = D(D - 1)...(D - rank + 1)."""
        result = _ONE
        for shift in range(rank):
            result = result * cls((Fraction(-shift), Fraction(1)))
        return result

    @property
    def is_zero(self) -> bool:
        return not self._coeffs

    @property
    def degree(self) -> int:
        return len(self._coeffs) - 1

    def __bool__(self) -> bool:
        return bool(self._coeffs)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, QPoly):
            return self._coeffs == other._coeffs
        if isinstance(other, (int, Fraction)):
            return self == QPoly.const(other)
        return NotImplemented

    def __hash__(self) -> int:
        return hash(self._coeffs)

    def __neg__(self) -> "QPoly":
        return QPoly(tuple(-c for c in self._coeffs))

    def __add__(self, other: "QPoly | int | Fraction") -> "QPoly":
        if not isinstance(other, QPoly):
            other = QPoly.const(other)
        n = max(len(self._coeffs), len(other._coeffs))
        out = [
            (self._coeffs[i] if i < len(self._coeffs) else Fraction(0))
            + (other._coeffs[i] if i < len(other._coeffs) else Fraction(0))
            for i in range(n)
        ]
        return QPoly(tuple(out))

    def __sub__(self, other: "QPoly | int | Fraction") -> "QPoly":
        if not isinstance(other, QPoly):
            other = QPoly.const(other)
        return self + (-other)

    def __mul__(self, other: "QPoly | int | Fraction") -> "QPoly":
        if isinstance(other, (int, Fraction)):
            frac = other if isinstance(other, Fraction) else Fraction(other)
            if frac == 0 or not self._coeffs:
                return _ZERO
            return QPoly(tuple(c * frac for c in self._coeffs))
        if not self._coeffs or not other._coeffs:
            return _ZERO
        out = [Fraction(0)] * (len(self._coeffs) + len(other._coeffs) - 1)
        for i, a in enumerate(self._coeffs):
            if a == 0:
                continue
            for j, b in enumerate(other._coeffs):
                if b != 0:
                    out[i + j] += a * b
        return QPoly(tuple(out))

    def __rmul__(self, other: int | Fraction) -> "QPoly":
        return self * other

    def evaluate(self, d_value: int | Fraction) -> Fraction:
        total = Fraction(0)
        d_frac = d_value if isinstance(d_value, Fraction) else Fraction(d_value)
        for c in reversed(self._coeffs):
            total = total * d_frac + c
        return total

    def to_sparse_power_basis(self) -> list[dict[str, int]]:
        return [
            {"power": p, "num": c.numerator, "den": c.denominator}
            for p, c in enumerate(self._coeffs)
            if c != 0
        ]

    @classmethod
    def from_sparse_power_basis(cls, records: list[dict[str, int]]) -> "QPoly":
        if not records:
            return _ZERO
        max_p = max(int(item["power"]) for item in records)
        coeffs = [Fraction(0)] * (max_p + 1)
        for item in records:
            coeffs[int(item["power"])] += Fraction(int(item["num"]), int(item["den"]))
        return cls(tuple(coeffs))


_ZERO = QPoly(())
_ONE = QPoly((Fraction(1),))
