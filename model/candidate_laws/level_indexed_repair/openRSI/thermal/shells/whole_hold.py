"""Period and interference checks on 19 and 40. See WHOLE_HOLD.md."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "seven.py"))
SIZE = 10**12
U = 10**6
COLUMNS = [(phase, jump) for phase in range(3) for jump in (0, 3)]


def root(r):
    x = Q(150, r)
    floor = isqrt(int(SIZE**2 * x))
    lo, hi = Q(floor, SIZE), Q(floor + 1, SIZE)
    assert lo**2 <= x < hi**2
    return lo, hi


def slopes():
    y, Y = root(147)
    z, Z = root(144)
    # Bound k by bounding numerator and denominator separately.
    low = (1 + z - 2 * Y) / (2 * (Z - y))
    high = (1 + Z - 2 * y) / (2 * (z - Y))
    assert Q(15076, U) < low < high < Q(15077, U)
    d, D = 1 - Y * (1 - low), 1 - y * (1 - high)
    assert Q(5076, U) < d < D < Q(5077, U)
    return (d, D), (low, high)


def prices(side, x):
    # Affine in x = d at 19 or k at 40. Trial labels never enter.
    v = Q(370, U)
    if side == 0:
        c = Q(1400, U)
        a = (1 - 47 * x - 129 * v - 3 * c) / 66
        return (a, a + x, v, v + x, v, c)
    h = Q(7300, U)
    a = x - 2 * v
    b = a + (1 - 50 * x - 23 * (h - v)) / 43
    return (a, b, v, h, v, h)


def slots(m):
    # Count the unique initial jump of two with the jump of three.
    word = []
    for i in range(2, len(m)):
        jump = m[i] - m[i - 1]
        if jump == 2:
            assert i == 3 and len(m) == 198 * 104 + 1
            jump = 3
        word.append((i % 3, jump))
    return word


def enclose(m, side, j, r):
    length = 198 if not side else r
    word = slots(m)
    assert word == word[:length] * 103 + word[: length - 1]
    counts = tuple(word[:length].count(key) for key in COLUMNS)
    assert sum(counts) == length
    # Equality of affine functions verified at two rational arguments.
    for x in (Q(0), Q(1)):
        assert (
            sum(a * b for a, b in zip(counts, prices(side, x), strict=True))
            == 1 - j * x
        )
    low, high = slopes()[side]
    early, late = root(r) if side else (Q(1), Q(1))
    bounds = {}
    for key, x, y in zip(COLUMNS, prices(side, low), prices(side, high), strict=True):
        bounds[key] = int(SIZE * early * min(x, y)), int(SIZE * late * max(x, y)) + 1
        assert bounds[key][0] > 0
    origin = (0 if not side else (-10750, -6200, -2220)[j]) * (SIZE // U)
    a = [None, origin]
    b = [None, origin]
    for key in word:
        u, v = bounds[key]
        a.append(a[-1] + u)
        b.append(b[-1] + v)
    return counts, a, b


def check():
    read = S["S"]["T"]["READ"]
    panels = read(HERE / "seven.json.gz", S["DIGEST"])
    for rev, (key, *trials) in zip((False, True), panels, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118] and len(trials) == 7
        counts = []
        for (g, start, *laps), _ in trials:
            r = S["allocations"]()[tuple(g)]
            assert start == [121, 122] and len(laps) == 104
            assert all(tuple(map(len, w)) == (198, r) for _, w in laps)
            f, h = [
                [0] + [v - start[1 - i] for _, w in laps for v in w[i]] for i in (0, 1)
            ]
            j = (150 - r) // 3
            assert r == 150 - 3 * j and j in (0, 1, 2)
            a, x, X = enclose(f, 0, j, r)
            b, y, Y = enclose(h, 1, j, r)
            counts.append(a + b)
            assert all(x[i] > Y[k] + SIZE // 4000 for i, k in enumerate(f) if k > 0)
            assert all(y[i] > X[k] + SIZE // 4000 for i, k in enumerate(h) if k > 0)
        # The last-to-last comparisons avoid the initial mark completely.
        assert counts[0] == (22, 44, 63, 3, 63, 3, 7, 43, 42, 8, 35, 15)
        assert counts[3] == (26, 40, 61, 5, 63, 3, 5, 43, 38, 10, 35, 13)
        assert all(
            x + z == 2 * y
            for x, y, z in zip(counts[0], counts[1], counts[3], strict=True)
        )
        assert counts[3] != counts[6]
    # Absolute square-root period at 40 violates the midpoint. Bound
    # the relative error needed for any three periods satisfying it.
    yl, yh = root(147)
    zl, zh = root(144)
    x0 = 1 / zh
    x1 = 1 / zl
    assert (2 / yh - 1 - x1) / (2 / yh + 1 + x1) > Q(26, U)
    assert (2 / yl - 1 - x0) / (2 / yl + 1 + x0) < Q(27, U)
    print(
        "Rows 1, 2, 4: affine periods. Square-root rate fit for all 7 x 104 at both priorities."
    )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
