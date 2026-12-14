"""Exact positive-shell controls. These are calibration examples, not sphere data."""

from fractions import Fraction as F
from itertools import product
from math import cos, sin, tan


def cap(sources, x):
    return sum(w * max(x - u, 0) for u, w in sources)


def interval(xs, ys, eps):
    a, b, c = xs
    p, q, r = ys
    i, j, k = eps
    return (q - p - i - j) / (b - a), (r - q + j + k) / (c - b)


def build(xs, ys, mass):
    # Recover the specified enclosed mass without negative sources.
    a, b, c = xs
    first = ys[0] / a
    lo, hi = interval(xs, ys, (0, 0, 0))
    assert 0 <= first <= lo <= mass <= hi
    return [(0, first), (a, lo - first), (b, mass - lo), ((b + c) / 2, 2 * (hi - mass))]


def test_sharp_with_or_without_core():
    xs = [F(i, 4) for i in (1, 2, 3)]
    ys = [F(0), F(0), F(1, 4)]
    for i in range(25):
        mass = F(i, 24)
        dist = build(xs, ys, mass)
        assert [cap(dist, x) for x in xs] == ys
        assert sum(w for u, w in dist if u <= xs[1]) == mass
    assert cap([(F(5, 8), -2)], xs[2]) < 0


def test_noise_and_arbitrary_shells():
    xs = [F(1, 4), F(1, 2), F(3, 4)]
    eps = [F(i, 1000) for i in (1, 2, 3)]
    for weights in product(range(3), repeat=5):
        dist = list(zip([F(i, 8) for i in (0, 3, 4, 5, 7)], weights, strict=True))
        centre = sum(w for u, w in dist if u <= xs[1])
        ys = [cap(dist, x) for x in xs]
        lo, hi = interval(xs, ys, [0] * 3)
        for bound in (lo, hi):
            alt = build(xs, ys, bound)
            assert [cap(alt, x) for x in xs] == ys
            assert sum(w for u, w in alt if u <= xs[1]) == bound
        for signs in product((-1, 1), repeat=3):
            noisy = [x + s * e for x, s, e in zip(ys, signs, eps, strict=True)]
            lo, hi = interval(xs, noisy, eps)
            assert lo <= centre <= hi
    # Signed excess in the outer shell reverses the ordering.
    ys = [cap([(0, 1), (F(5, 8), -1)], x) for x in xs]
    assert interval(xs, ys, [0] * 3) == (1, F(1, 2))


def test_change_of_radius_and_signed_kernel():
    sources = [(0.06, 1.0), (0.2, -2.0), (0.24, 0.3)]
    energy = sum(w for _, w in sources)
    moment = sum(w * cos(t) for t, w in sources)
    for a in (0.3, 0.7, 1.2, 2.3):
        r = tan(a / 2)
        angle = sum(w * (cos(t) - cos(a)) for t, w in sources) / sin(a)
        assert abs(angle - ((moment + energy) * r + (moment - energy) / r) / 2) < 1e-14
