"""One launch, arbitrary ordered radii, exact identities and finite clock margins."""

import json
from fractions import Fraction as F

from flint import arb, ctx
from sympy import diff, factor, log, sqrt, symbols

from . import ruler


def test_concavity_and_margins():
    a, m, l = symbols("a m l", positive=True)
    h = 1 - m / a - l * a**2
    p, q, r = (diff(h, a, k) for k in range(1, 4))
    assert factor(3 * q**2 - 2 * p * r - 12 * l * (l + 4 * m / a**3)) == 0
    # P = -F''/F'^2, derivative with respect to F on either branch.
    P = -q / p**2
    assert factor(diff(P, a) / p - P**2 / 2 - (3 * q**2 - 2 * p * r) / (2 * p**4)) == 0
    y, b = symbols("y b", positive=True)
    assert (
        factor(
            1 / y + b / (1 - b * y) + b / (1 - b * y) ** 2 - 1 / (y * (1 - b * y) ** 2)
        )
        == 0
    )
    for alpha, ratio in ((F(1, 2), F(200, 189)), (F(9, 10), F(392, 341))):
        assert F(8, 9) / (1 - 1 / (3 - alpha) ** 2) == ratio > 1


def test_both_radial_orientations():
    x, alpha, A, C, u, r = symbols("x alpha A C u r", positive=True)
    q = symbols("q", real=True)
    y = 1 - alpha / x
    for s in (1, -1):
        # u=|F'|, p=F', q=F'', r=F'''. The inverse derivative is signed.
        p = s * u
        P = -q / p**2
        curvature = 3 * q**2 - 2 * p * r

        def dy(f, s=s, p=p):
            return A * (diff(f, u) * s * q + diff(f, q) * r) / p

        def dx(f):
            return diff(f, x) + diff(y, x) * dy(f)

        v = sqrt(u / C)
        assert factor(dy(dy(v)) / v + A**2 * curvature / (4 * p**4)) == 0
        slope = s * C * (A * diff(y, x) / p) / (A * y)
        assert factor(slope - C * alpha / (x * (x - alpha) * u)) == 0
        bound = (
            1 / (x - alpha) ** 2 - 1 / x**2 + (A * alpha * P / x - 2) ** 2 / (2 * x**2)
        )
        slack = (A * diff(y, x)) ** 2 * curvature / (2 * p**4)
        assert factor(dx(dx(log(slope))) - bound - slack) == 0

    # Pure de Sitter on the inward branch, 0 < A*z < 1.
    z, L = symbols("z L", positive=True)
    radius = sqrt((1 - A * z) / L)
    assert factor(-C * diff(radius, z) / (A * z) - C / (2 * L * radius * z)) == 0
    assert factor((2 * L * radius / C) ** 2 - 4 * L * (1 - A * z) / C**2) == 0


def check_intervals(lower, upper):
    # Monotone primitive for the affine comparator v(y) = sqrt(3.6)(1-1.12 y).
    b = arb(28) / 25

    def primitive(y):
        t = 1 - b * y
        return (y / t).log() + 1 / t

    assert lower[0] > 0 and b * upper[-1] < 1
    assert all(hi < lo for hi, lo in zip(upper[:-1], lower[1:], strict=True))
    # For the outer interval, divide its duration by three station steps.
    first = primitive(lower[1]) - primitive(upper[0])
    middle = primitive(upper[2]) - primitive(lower[1])
    last = (primitive(lower[3]) - primitive(upper[2])) / 3
    assert first > arb("3.80") and middle < arb("3.46") and last > arb("3.80")
    assert min(first, last) > arb("3.6") * arb("1.03")
    assert middle < arb("3.6") * arb(".97")


def test_single_launch_on_both_guides():
    data = json.loads(ruler.OUT.read_bytes())
    stations = (1, 2, 3, 6)
    with ctx.workprec(192):

        def bands(t, e):
            check_intervals(
                [2 * (x - e) ** 2 for x in t], [2 * (x + e) ** 2 for x in t]
            )

        # Exact registered pilot, with a perturbation before squaring.
        bands([((1 - arb(9) / (10 * j)) / 2).sqrt() for j in stations], arb(".006"))
        for label in ("guide", "fork"):
            rows = data[label]["plus"]["stations"][:3] + [data["further"][label]]
            for j, row in zip(stations, rows, strict=True):
                direct = row["direct"]
                assert direct["range"] == direct["source_writes"] == j
                assert F(direct["prompt_probability"]) == F(9, 5 * 4**j)
                assert direct["survivors"][-1] > 0
            bands([arb(r["clock"]) / data["attempts"] for r in rows], arb(".005"))
