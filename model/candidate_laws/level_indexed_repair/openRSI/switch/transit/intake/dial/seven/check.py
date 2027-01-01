"""Check the two clocks, exact phase aliases and a seven-probe test at 233."""

from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path
from runpy import run_path


def forecasts():
    base = run_path(str(Path(__file__).resolve().parents[1] / "launch.py"))
    # Includes both receipt tapes, both priorities and the strict clock witnesses.
    base["main"]()
    out = []
    for m, fixed in ((12, False), (13, True)):
        ((k, _, i, j, _),) = base["candidates"](m, fixed)[1]
        assert i + j == k
        out.append(F(i, k))
    assert out == [F(5, 7), F(8, 13)]
    return out


def dist(t):
    return abs(t - round(t))


def aliases(x, y):
    t = F(1, 18)
    left = {(t + j) * x % 1 for j in range(7)}
    right = {(t + j) * y % 1 for j in range(13)}
    assert len(left) == 7 and len(right) == 13
    assert {j * x % 1 for j in range(7)} == {F(j, 7) for j in range(7)}
    assert {j * y % 1 for j in range(13)} == {F(j, 13) for j in range(13)}
    assert min(dist(a - b) for a in left for b in right) == F(1, 182)
    radius = min(dist(a - b) for a in left for b in right) / (x + y)
    assert radius == F(1, 242) and x * (t - radius) == y * (t + radius)
    assert all(dist(7 * (a - x * t)) == 0 for a in left)
    residual = {dist(7 * (b - x * t)) for b in right}
    assert residual == {F(2 * j + 1, 26) for j in range(7)}
    assert min(residual) - 7 * y * radius == 7 * x * radius
    assert 7 * x * radius < F(1, 2)
    assert [n for n in range(8) if n * x % 1 == 0 and n * y % 1 != 0] == [7]
    return radius


def product():
    # Multiply (1-z omega^j), tracking residues of seventh roots of unity.
    a = Counter({(0, 0): 1})
    for j in range(7):
        for (k, t), c in list(a.items()):
            a[k + 1, (t + j) % 7] -= c
    for k in range(1, 7):
        assert [a[k, t] for t in range(7)] == [(-1) ** k * comb(7, k) // 7] * 7
    assert a[0, 0] == 1 and a[7, 0] == -1
    # Keeping all seven reports has peak 4/4^7. Compare coherent readouts.
    return F(4, 4**7), F(2, 2**7), F(1)


def atan_pair(q):
    # Alternating series at 1/q. The even number of terms gives a lower bound.
    lo = sum(F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(10))
    return lo, lo + F(1, 21 * q**21)


def sine_squared(x):
    assert 0 <= x <= F(1, 26)
    a, b = atan_pair(5)
    c, d = atan_pair(239)
    # Machin's identity for pi, then alternating bounds for sine.
    lo, hi = (16 * a - 4 * d) * x, (16 * b - 4 * c) * x
    assert 0 <= lo <= hi < 1

    def partial(t):
        return t - t**3 / 6 + t**5 / 120 - t**7 / 5040

    return partial(lo) ** 2, (partial(hi) + hi**9 / 362880) ** 2


def comparison(radius, factor):
    # On a flag guess the second clock. On no flag guess the first
    # with probability 1/(2-U-L) using valid rational bounds.
    upper = factor * sine_squared(5 * radius)[1]
    lower = factor * sine_squared(F(1, 26) - F(56, 13) * radius)[0]
    assert 0 <= upper < lower < 1 - upper
    first = 1 / (2 - upper - lower)
    success = (1 - upper) * first
    assert F(1, 2) < success == 1 - (1 - lower) * first and 0 < first <= 1
    return int(10**10 * (success - F(1, 2)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    radius = aliases(*forecasts())
    gains = [[comparison(r, v) for v in product()] for r in (F(0), F(1, 484))]
    assert gains == [[8867, 567607, 36588527], [4606, 294830, 18959240]]
    print("Ambiguity starts at", radius, "turn. Certified gains in 1e-10", gains)
