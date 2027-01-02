"""Four answers, exact spectral control and errors. Run python3 -IBS two_turns.py."""

from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path


def windows():
    """Check the two enclosures separately in the signed books of all 28 trials."""
    p = run_path(str(Path(__file__).with_name("local_past.py")))
    count = 0
    for rev, _, _, _, words, _ in p["trials"]():
        books = p["T"]["P"]["decode"](words, rev)
        arcs = p["T"]["predecessors"](books)
        w = books[23]
        ends = [0] + [k for k in range(1, len(w)) if (w[k - 1] > 0) != (w[k] > 0)]
        arrivals = [0] + [k for k, v in enumerate(books[40], 1) if v > 0]
        rows = []
        for start, lo, hi in ((3, 1, 2), (21, 4, 6)):
            stops = ends[start : start + 4]
            rows.append([tuple(w[k - 2 : k]) for k in stops])
            assert len(set(rows[-1])) == 4
            assert (40, arrivals[lo]) in p["past"](arcs, (23, stops[0]))
            assert (23, stops[-1]) in p["past"](arcs, (40, arrivals[hi]))
        first, second = rows
        assert first[0] in ((38, 40), (40, 38)) and first[0] not in second
        assert second[0] in ((10, 38), (38, 10), (-10, 38)) and second[0] not in first
        count += 1
    assert count == 28


def moments(x):
    return x, 2 * x**2 - 1, 4 * x**3 - 3 * x


def control():
    weights = (Q(2, 5), Q(16, 35), Q(1, 7))
    assert sum(weights) == 1
    assert 5 * weights[1] / 2 == Q(8, 7) > 1
    nodes = Q(-1, 2), Q(3, 4), Q(-1)
    for j in range(3):
        assert sum(w * moments(x)[j] for x, w in zip(nodes, weights, strict=True)) == 0
    # Four evaluations determine the cubic.
    for x in (*nodes, Q(1)):
        a, b, c = moments(x)
        assert (
            Q(9, 4) * a - 2 * b + c - Q(7, 8) == 4 * (x + Q(1, 2)) * (x - Q(3, 4)) ** 2
        )
    assert Q(7, 2) ** 2 > Q(16**2, 27)
    # The middle-gap comparison leaves at least q/16 on [0,1/4].
    assert Q(1, 2) - Q(7, 4) / 4 == Q(1, 16)


def root(x):
    unit = 10**14
    r = isqrt(x.numerator * unit**2 // x.denominator)
    return Q(r, unit), Q(r + 1, unit)


def budget(weights):
    squares = [Q(0)] * 4
    for (i, j), w in weights.items():
        squares[i] += w**2
        squares[j] += w**2
    assert sum(map(abs, weights.values())) == Q(21, 4)
    return sum(root(v)[1] for v in squares)


def errors():
    cap = Q("7.76")
    assert budget({(0, 1): Q(9, 4), (1, 3): -2, (0, 3): 1}) < cap
    assert budget({(1, 2): Q(9, 4), (0, 2): -1, (1, 3): -1, (0, 3): 1}) < cap
    assert (1 - Q(9, 100)) / Q(11, 2) > Q(1, 7)
    for n, lower in [(100, "0.13010"), (1000, "0.14158"), (10000, "0.14273")]:
        assert (7 - 8 * cap / n - Q(42, n**2)) / 49 > Q(lower)


def trig(x, k):
    """Cosine (0) or sine (1) by alternating sums with decreasing omitted tail."""
    assert 0 < x < 4 and k in (0, 1)
    terms = [(-1) ** j * x ** (2 * j + k) / factorial(2 * j + k) for j in range(16)]
    return sum(terms), sum(terms[:-1])


def slope():
    # Sine changes sign only at pi in (3,4). Cosine decreases on (0,1).
    lo, hi = Q("3.141592653589"), Q("3.141592653590")
    assert trig(lo, 1)[0] > 0 > trig(hi, 1)[1]
    t, T = Q("0.722734247813"), Q("0.722734247814")
    assert trig(t, 0)[0] > Q(3, 4) > trig(T, 0)[1]
    # The two contributions to K_1. Their K_2 multipliers are -1 and 3/2.
    g, G = 2 * lo * root(3)[0] / 15, 2 * hi * root(3)[1] / 15
    h, H = 4 * t * root(7)[0] / 35, 4 * T * root(7)[1] / 35
    d, D = (g - 3 * H / 2) / (g + H), (G - 3 * h / 2) / (G + h)
    assert Q("0.42128764") < d < D < Q("0.42128765")
    a, A = Q(3, 4) + d / 3, Q(3, 4) + D / 3
    b, B = Q(3, 4) - 2 * D / 3, Q(3, 4) - 2 * d / 3
    assert 0 < b < B < a < A
    lower = 16 * (root(a**2 + 2)[0] + root(a**2 + b**2 + 1)[0]) / 49
    upper = 16 * (root(A**2 + 2)[1] + root(A**2 + B**2 + 1)[1]) / 49
    assert Q("1.00897109") < lower < upper < Q("1.00897110")


def check():
    control()
    errors()
    slope()
    windows()
    print(
        "Two windows in 28 trials. Sharp tail 1/7. Error slope in (1.00897109, 1.00897110)."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
