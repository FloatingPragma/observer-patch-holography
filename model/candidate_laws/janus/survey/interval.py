"""Exact interval test for the sign and second variation of the labelled Fisher ruler."""

from fractions import Fraction as F
from math import comb
from itertools import product


class Poly(tuple):
    """Polynomial in x = z squared, constant term first."""

    def __new__(cls, *values):
        while len(values) > 1 and not values[-1]:
            values = values[:-1]
        return tuple.__new__(cls, values)

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        out = [0] * max(len(self), len(other))
        for row in (self, other):
            for i, a in enumerate(row):
                out[i] += a
        return Poly(*out)

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other = Poly(other)
        out = [0] * (len(self) + len(other) - 1)
        for i, a in enumerate(self):
            for j, b in enumerate(other):
                out[i + j] += a * b
        return Poly(*out)

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-1) * other

    def d(self):
        return (
            Poly(*[i * x for i, x in enumerate(self) if i])
            if len(self) > 1
            else Poly(0)
        )

    def at(self, x):
        return sum(a * x**i for i, a in enumerate(self))

    def positive(self, limit):
        """Check coefficients of (1+u)^degree f(limit*u/(1+u)), including the endpoint."""
        n = len(self) - 1
        for j in range(n + 1):
            assert (
                sum(self[i] * limit**i * comb(n - i, j - i) for i in range(j + 1)) > 0
            )
        return n + 1


def rational(h):
    """Return the scalar as a rational function of x using the two metric sums."""
    h = F(h)
    x = Poly(0, 1)
    law = ((F(1), h), (F(1, 5), 1 - h))
    factors = {r: Poly(1, -r) for r in (1, F(1, 5), F(1, 25))}
    D = factors[1] * factors[F(1, 5)] * factors[F(1, 25)]
    P = Q = Poly(0)
    for (i, p), (j, q) in product(law, repeat=2):
        term = Poly(i * p * q)
        for k, fac in factors.items():
            if k != i * j:
                term = term * fac
        P = P + term
        Q = Q + j * term
    S = P * P - x * Q * Q
    L = S.d() * D - 2 * S * D.d()
    M = Q.d() * D - Q * D.d()
    J = P * (Q + 2 * x * Q.d()) - 2 * x * Q * P.d()
    return (
        x * L * L * Q + 3 * J * J * D * D * Q - 4 * x * L * M * S,
        2 * Q * Q * D * S * S,
    )


def certificate():
    n, d = rational(F(1, 6))
    # f=-dR/dx = b/d². For c use 2(1-x) f' - f = c/d³.
    b = n * d.d() - n.d() * d
    c = Poly(2, -2) * (b.d() * d - 2 * b * d.d()) - b * d
    limit = F(9, 10)
    return dict(
        through_z_squared=str(limit),
        positive_coefficients=[p.positive(limit) for p in (d, b, c)],
    )


if __name__ == "__main__":
    print(certificate())
