"""Exact bounds for the response of pair entropy to ellipsoid area."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
BASE = next(p for p in HERE.parents if p.name == "level_indexed_repair")
S = run_path(str(BASE / "experiments/tidal_shape/reply_area/three/surface.py"))


def logarithm(r):
    """Bound log(r) for r>=1 by the positive series for twice atanh."""
    assert r >= 1
    x = (r - 1) / (r + 1)
    n = 80
    lower = sum(2 * x ** (2 * j + 1) / (2 * j + 1) for j in range(n))
    return lower, lower + 2 * x ** (2 * n + 1) / ((2 * n + 1) * (1 - x * x))


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


def ratio(a, b):
    assert min(a) > 0 and min(b) > 0
    return a[0] / b[1], a[1] / b[0]


def section(q, v, pair):
    # pair contains the exterior multiplicities relative to the inside.
    x, y = sorted(pair)
    s = 2 - x - y
    z = 2 + 3 * (x + y)
    assert v == s / z
    # Q follows from three squared spoke lengths and C times 1 = 1.
    trace = F(1, 3) + s + 3 * (F(4, 9) + x * x + y * y) / z
    assert trace - 1 + v == q
    area, derivative = S["bounds"](q, volume=v, radius=F(3, 2), terms=128)
    g = tuple(value / (2 * (y - x)) for value in logarithm(y / x))
    entropy = tuple(
        a + 3 * (x * b + y * c) / z
        for a, b, c in zip(
            logarithm(z), logarithm(1 / x), logarithm(1 / y), strict=True
        )
    )
    return area, derivative, g, ratio(g, derivative), entropy


def check():
    surveys = R["check"]()
    v, qa, pair_a = surveys["A"]
    vb, qb, pair_b = surveys["B"]
    assert vb == v and qa < qb
    a, da, ga, eta, ha = section(qa, v, pair_a)
    b, db, gb, etb, hb = section(qb, v, pair_b)
    assert ga[1] < gb[0] and db[1] < da[0]
    diff = minus(b, a)
    drop = minus(ha, hb)
    secant = ratio(drop, diff)
    assert eta[1] < secant[0] < secant[1] < etb[0]
    line = tuple(k * (qb - qa) for k in ga)
    tangent = tuple(k * (qb - qa) for k in da)
    predicted = (eta[0] * diff[0], eta[1] * diff[1])
    slack = minus(drop, predicted)
    entropy_slack = minus(drop, line)
    curvature = minus(tangent, diff)
    assert entropy_slack[0] > 0 and curvature[0] > 0
    for name, value, floor in (
        ("area A", a, 672287184919137),
        ("area B", b, 673116623385437),
        ("g A", ga, 81370001014212),
        ("g B", gb, 81564921820561),
        ("eta A", eta, 27948165171315),
        ("eta B", etb, 28047609215719),
        ("secant", secant, 27997819252665),
        ("predicted", predicted, 231812832556),
        ("drop", drop, 232224682606),
        ("slack", slack, 411850050),
        ("entropy slack", entropy_slack, 277414438),
    ):
        S["certify"](name, value, floor)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
