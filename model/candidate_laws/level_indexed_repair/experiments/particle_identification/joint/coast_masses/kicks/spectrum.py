"""Recover inverse-mass moments from signed collinear radar velocities at seven doses."""

from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
from runpy import run_path


LINES = Path(__file__).resolve().parents[3] / "families" / "lines" / "moments.py"
moments = run_path(str(LINES))


def observe(ensemble, dose, order):
    return sum(w * (u + dose * b) ** order for w, u, b in ensemble)


def recover(books):
    """books[k][r] is the r-th raw velocity moment at a fixed signed dose k."""
    return [
        sum(
            (-1) ** (r - k) * comb(r, k) * books[k][r] for k in range(r + 1)
        ) / factorial(r)
        for r in range(7)
    ]


def audit(ensemble):
    assert all(w > 0 and b > 0 for w, u, b in ensemble)
    assert sum(w for w, u, b in ensemble) == 1
    books = [[observe(ensemble, k, r) for r in range(7)] for k in range(7)]
    mu = recover(books)
    assert mu == [sum(w * b**r for w, u, b in ensemble) for r in range(7)]
    p = moments["least_cubic"](mu)
    residual = sum(a * m for a, m in zip(moments["square"](p), mu, strict=True))

    def symmetric(order):
        return (observe(ensemble, 1, order) + observe(ensemble, -1, order)) / 2

    slope = (observe(ensemble, 1, 1) - observe(ensemble, -1, 1)) / 2
    variance = symmetric(2) - books[0][2] - slope**2
    assert slope == mu[1] and variance == mu[2] - mu[1]**2
    return mu, p, residual


def main():
    # The two preparations have identical moments through order five. Their
    # initial velocities are correlated with the impulse responses.
    def ensemble(parity):
        return [
            (F(comb(6, i), 32), F(i * i - 11, 7), F(i + 1, 8))
            for i in range(parity, 7, 2)
        ]

    mu3, cubic, held3 = audit(ensemble(1))
    mu4, other_cubic, held4 = audit(ensemble(0))
    assert mu3[:6] == mu4[:6] and cubic == other_cubic
    assert cubic == [F(-3, 32), F(11, 16), F(-3, 2), F(1)]
    assert held3 == 0 and held4 == F(45, 524288)
    print("Three and four distinct positive kick responses have identical moments 0–5.")
    print("Held mean squared residuals:", held3, held4)
    print("Three positive slopes 1/4, 1/2, 3/4 give mass ratios 6:3:2.")

    # A velocity increment common to unequal masses conceals every mass split.
    velocity_drive = [(w, u, F(1)) for w, u, b in ensemble(1)]
    for k in range(7):
        assert observe(velocity_drive, k, 1) == observe(velocity_drive, 0, 1) + k
    assert all(b == 1 for w, u, b in velocity_drive)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
