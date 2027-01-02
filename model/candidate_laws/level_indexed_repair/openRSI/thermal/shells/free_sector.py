"""Exact price interval and independent three-sector test. See FREE_SECTOR.md."""

from math import gcd
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SIX = run_path(str(HERE / "six_cuts.py"))
P = (-587, 44, 621)
OFFSETS = {10: (2193, -612, -1815), 12: (-14400, 14400, 0)}
M = 10**9
LO = 937457974
HI = LO + 1


def contents(row):
    grant, start, *laps = row
    f, g = [
        [0] + [k - start[1 - i] for _, raw, *_ in laps for k in raw[i]] for i in (0, 1)
    ]
    L, R = [len(w) for w in laps[0][1]]
    return f, g, L, R


def tests(f, g, L, R):
    for i, j in enumerate(f):
        if j > 0:
            yield i, j, 1
    for j, i in enumerate(g):
        if i > 0:
            yield i, j, -1
    for h in range(1, 6):
        yield h * L + 1, h * R, 1
        yield h * L, h * R + 1, -1


def poly(f, g, L, R, i, j):
    return i * R - j * L, f[i] * R + i * L - g[j] * L - j * R, f[i] * L - g[j] * R


def sign(a, b):
    # Lower bound on a + b times the root of P, scaled by M.
    return M * a + b * (LO if b >= 0 else HI)


def verify(row, k, rev):
    f, g, L, R = contents(row)
    assert SIX["verify"](row, rev) == (L, R)
    assert len(f) == 6 * L + 1 and len(g) == 6 * R + 1
    for marks, n in [(f, L), (g, R)]:
        assert all(a <= b for a, b in zip(marks[1:], marks[2:]))
        assert all(marks[i + n] - marks[i] == L + R - n for i in range(n, 5 * n + 1))
    if k <= 7:
        assert f[1:7] == [-1, -1, 1, 1, 1, 4]
        assert all((g[j] - g[j - 1]) % 3 == 0 for j in range(2, len(g)))
    if k == 10:
        assert row[0] == [0, 0, 260, 0, 0, 780]
        assert (L, R) == (192, 432)
        assert (f[193], g[432], f[1124], g[2380]) == (430, 191, 2374, 1124)
        upper = poly(f, g, L, R, 193, 432)
        lower = poly(f, g, L, R, 1124, 2380)
        assert tuple(s - t for s, t in zip(upper, lower)) == tuple(48 * v for v in P)
    shift = OFFSETS.get(k, (0, 0, 0))
    seen = set()
    for i, j, s in tests(f, g, L, R):
        a, b, c = [s * (n - m) for n, m in zip(poly(f, g, L, R, i, j), shift)]
        # Bernstein coefficients at root, middle and 1. Reduce root squared by P.
        assert sign(621 * a + 587 * c, 621 * b - 44 * c) >= 0
        assert sign(2 * a + b, b + 2 * c) > 0
        assert a + b + c > 0
        if k == 10 and (i, j) in [(193, 432), (1124, 2380)]:
            seen.add((i, j))
    if k == 10:
        assert len(seen) == 2


def check():
    a, b, c = P
    assert M * M * a + M * LO * b + c * LO**2 < 0 < M * M * a + M * HI * b + c * HI**2
    assert F(14, 15) < F(LO, M) < F(HI, M) < F(15, 16)
    panel = SIX["READ"](HERE / "six_cuts.json.gz", SIX["DIGEST"])
    assert [key for key, *rows in panel] == [
        [r, 0, 0, 0, 113, 118] for r in (False, True)
    ]
    for key, *rows in panel:
        assert len(rows) == 13
        for k, row in enumerate(rows, 1):
            verify(row, k, key[0])
    choices = [
        (n, m)
        for n in range(1, 20)
        for m in range(n)
        if gcd(n, m) == 1 and m % 3 == 0 and m * M > LO * n
    ]
    assert choices == [(16, 15), (19, 18)]
    for n, m in choices:
        assert n % 3 == 1
        assert all((n + m * j) % 3 == 1 for j in range(16))
        assert F(n, 2 * n + 3 * m) == (F(16, 77) if n == 16 else F(19, 92))
        # Three equally weighted phases at the halfway stop.
        assert n % 6 == (4 if n == 16 else 1)
    print(
        "All 13 rows and both priorities. Root lies strictly between",
        LO,
        HI,
        "in billionths.",
    )
    print("First reduced receipt and mark prices for an autonomous qutrit:", choices)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
