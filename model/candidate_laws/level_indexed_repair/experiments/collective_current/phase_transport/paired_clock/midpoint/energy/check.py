"""Rational certificate for four distinct answers at arbitrary positive gaps."""

from fractions import Fraction as F
from functools import cache
from math import factorial
from pathlib import Path
from runpy import run_path

SHAPE = 64
TIME = 32
STOP = F(13, 4)
SCALE = 10**7
MODULUS = SHAPE * TIME


def atan_bounds(q):
    terms = [F((-1) ** n, (2 * n + 1) * q ** (2 * n + 1)) for n in range(7)]
    return sum(terms[:-1]), sum(terms)


def pi_check():
    # pi = 16 atan(1/5) - 4 atan(1/239), with alternating-series brackets.
    lo, hi = atan_bounds(5)
    a, b = atan_bounds(239)
    assert F(355, 113) - F(1, 10**6) < 16 * lo - 4 * b < 16 * hi - 4 * a < F(355, 113)
    assert (F(355, 113) / 2) ** 13 / factorial(13) < F(1, 10**6)


@cache
def trig(turn):
    """Integer approximations to cos and sin of 2 pi turn / MODULUS."""
    quadrant, k = divmod(turn, MODULUS // 4)
    theta = F(2 * 355 * k, 113 * MODULUS)
    terms = [(-1) ** (i // 2) * theta**i / factorial(i) for i in range(13)]
    c = int(SCALE * sum(terms[::2]))
    s = int(SCALE * sum(terms[1::2]))
    return ((c, s), (-s, c), (-c, -s), (s, -c))[quadrant]


def score(i, j, k):
    def term(h, u, v):
        c, s = trig((h * k) % MODULUS)
        return u * c + v * s

    return (
        100 * k * SCALE // TIME
        + term(i, 22, 23)
        + term(j, 22, 23)
        + term(SHAPE - i - j, 10, 37)
        + term(SHAPE - i, 17, 10)
        + term(SHAPE - j, 17, 10)
        + term(SHAPE, 20, 3)
    )


def certify():
    pi_check()
    assert SCALE % TIME == 0 and SHAPE % 4 == 0 and (STOP * TIME).denominator == 1
    # i,j index a,c. The symmetry interchanging them halves the table.
    low, i, j, k = min(
        (score(i, j, k), i, j, k)
        for i in range(SHAPE // 4, SHAPE // 2 + 1)
        for j in range(i, 3 * SHAPE // 4 - i + 1)
        for k in range(int(STOP * TIME) + 1)
    )
    total = F(2 * (22 + 23) + (10 + 37) + 2 * (17 + 10) + (20 + 3), 100)
    assert total == F(214, 100) and STOP - total > 1
    grid = F(low, 100 * SCALE) - total * F(2, 10**6)
    error = 5 * total * ((STOP / SHAPE) ** 2 + F(1, TIME**2))
    assert grid > F(1056, 1000) and error < F(39, 1000)
    return grid, error, (i, j, k)


def evidence():
    lab = run_path(str(Path(__file__).resolve().parents[2] / "circuit.py"))
    (pair,) = [
        pairs for d, _, pairs in lab["records"](True) if d == (202, 1, True, 4, 28)
    ]
    codes = [b % 8 for b in bytes.fromhex(pair[1][1][1])]
    assert codes[50:55] == [5, 2, 0, 1, 5]
    assert sum(c >= 3 for c in codes[:51]) == 27
    return codes[50:55]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("B entries 51 to 55", evidence())
    print("Lower grid bound, interpolation allowance and minimizing node", certify())
