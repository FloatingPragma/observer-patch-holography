"""No Level 2 centre admits positive weights exact on all linear and quadratic bearings."""

from fractions import Fraction
from itertools import product

from flint import arb, ctx

from .test_slab import bearing, positions


def slab_limit(rays, a, b, c):
    # Zero mean forces E[t²] <= -lo*hi on the projection t.
    ts = [a * x + b * y + c * z for x, y, z in rays]
    lo = min(arb(0), min(t.lower() for t in ts))
    hi = max(arb(0), max(t.upper() for t in ts))
    return -lo * hi / (a * a + b * b + c * c)


def polynomial(x, y, z):
    # On a unit sphere with zero dipole and isotropic second moment E[F] = 9.
    return (
        27 * z * z
        - 34 * x * z
        - 40 * y * z
        - 12 * x * y
        - x * x
        + y * y
        - x
        + y
        + 10 * z
    )


def test_all_centres():
    with ctx.workprec(160):
        chart = positions(2)
        assert len(chart) == 317
        cases = [set() for _ in range(4)]
        for i, v in chart.items():
            rays = [bearing(q, v) for j, q in chart.items() if j != i]
            for k, axis in enumerate([(0, 0, 1), (1, 0, 6), (1, 1, 10)]):
                if slab_limit(rays, *axis) < arb(".32"):
                    cases[k].add(i)
                    break
            else:
                cases[3].add(i)
                assert all(polynomial(*r) < arb("8.82") for r in rays)
        assert len(cases[0]) == 308
        assert cases[1:] == [{95, 96, 103, 167, 245}, {11}, {2, 91, 92}]


def test_residual_margin():
    # F(r) = 9 + r^T A r + b^T r on the unit sphere.
    a = ((-10, -6, -17), (-6, -8, -20), (-17, -20, 18))
    b = (-1, 1, 10)
    assert sum(a[j][j] for j in range(3)) == 0
    for v in product((-1, 0, 1), repeat=3):
        q = sum(v[j] * a[j][k] * v[k] for j, k in product(range(3), repeat=2))
        assert polynomial(*v) == q + sum(
            9 * x * x + y * x for x, y in zip(v, b, strict=True)
        )
    assert sum(x * x for row in a for x in row) == 1938 < Fraction("44.1") ** 2
    assert sum(x * x for x in b) == 102 < Fraction("10.1") ** 2
    eps = Fraction(".0033")
    assert 3 * eps < Fraction(1, 3) - Fraction(".32")
    assert Fraction("54.2") * eps < Fraction(".18")
    assert 2 * Fraction(".0023") ** 2 < eps**2
