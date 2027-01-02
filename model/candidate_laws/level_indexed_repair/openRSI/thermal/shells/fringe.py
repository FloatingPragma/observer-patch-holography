"""Transfer two observed turns to an unread-clock contrast. See FRINGE.md."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE / "news.py"))
S = N["S"]


def weights(times2):
    # Independent affine offsets and scales cancel at the two stations.
    a, b, c = times2
    u = (b - c) / (a - c)
    v = (1 / b - 1 / c) / (1 / a - 1 / c)
    assert v / u == a / b and (1 - v) / (1 - u) == c / b
    return u, v


def bounds(w):
    # Positive rational enclosures for s. With p=x_a/x_b, q=x_c/x_b,
    # s=(1-q)/(p-q) is decreasing in both p and q for p>1>q.
    scale = 10**14

    def root(y):
        z = isqrt(int(y * scale**2))
        assert z**2 <= y * scale**2 < (z + 1) ** 2
        return F(z, scale), F(z + 1, scale)

    u, v = w
    p, q = root(v / u), root((1 - v) / (1 - u))
    assert p[0] > 1 > q[1] > 0
    return tuple((1 - q[j]) / (p[j] - q[j]) for j in (1, 0))


def model(phase, k, i, j):
    # Formal phases in cycles. Each coefficient index is an independent
    # nuisance angle or the clock slope. k is the measured hold fraction.
    return tuple(
        F(n == i) + F(n == 3 + j) + (k * phase if n == 6 else 0) for n in range(7)
    )


def relation(a, c, s):
    b = s * a + (1 - s) * c
    # Holds 0, sT and T. Distinct offsets for each preparation and hold.
    b0 = model(b, 0, 1, 0)
    a1 = model(a, s, 0, 1)
    a0 = model(a, 0, 0, 0)
    c1 = model(c, s, 2, 1)
    c2 = model(c, 1, 2, 2)
    observed = model(b, 1, 1, 2)
    assert (
        tuple(
            w + x - y - z + t for w, x, y, z, t in zip(b0, a1, a0, c1, c2, strict=True)
        )
        == observed
    )


def check():
    # Use the early detector on both priorities. Isolate the three distinct
    # responses and read the constant left count directly in the signed book.
    read = S["S"]["T"]["READ"]
    news = read(HERE / "news.json.gz", N["DIGEST"])
    books = read(HERE / "seven.json.gz", S["DIGEST"])
    assert len(news) == len(books) == 2
    for (key, *traces), (other, *rows) in zip(news, books, strict=True):
        assert key == other and len(rows) == 7
        ratios = set()
        for t, ((_, _, *laps), _) in zip(traces, rows, strict=True):
            r = N["predict"](t)
            w = S["event"](laps[0][0], 3)
            left = S["received"](w, key[0], 3, 8)
            assert left == 198 and all(
                tuple(map(len, raw)) == (left, r) for _, raw in laps
            )
            ratios.add(F(left, r))
        vals = sorted(ratios, reverse=True)
        assert vals == [F(198, r) for r in (144, 147, 150)]
        square = weights(vals)
        linear = weights([x * x for x in vals])
        assert square == (F(24, 49), F(1, 2))
        assert linear == (F(57024, 117649), F(99, 196))
        low, high = bounds(square)
        assert F(4923466066, 10**10) < low < high < F(4923466067, 10**10)
        lo, hi = bounds(linear)
        assert lo < F(24, 49) < hi
        assert (vals[1] - vals[2]) / (vals[0] - vals[2]) == F(24, 49)
        # Synthetic test, 196 cycles between a and c at T. At the short
        # linear hold, 96 cycles exactly. Square-root hold near 96.5.
        assert 196 * F(24, 49) == 96
        assert 0 < F(193, 2) - 196 * high < F(193, 2) - 196 * low < F(1, 14000)
        assert (F(4, 14000)) ** 2 < F(1, 10**7)
    for x in (F(1, 4), F(24, 49), low, high):
        relation(F(13, 10), F(7, 10), x)
    print("Weights at 40,19:", square, linear)
    print("Hold fractions in (0.4923466066,0.4923466067) and exactly 24/49")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
