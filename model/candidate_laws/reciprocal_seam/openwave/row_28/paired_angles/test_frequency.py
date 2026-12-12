from fractions import Fraction as F
import json
from math import acosh, asin, cos, hypot, isclose, sin, sqrt

from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.row_28.paired_angles import (
    frequency as f,
)


def test_same_path():
    out = f.measure()
    assert json.loads(json.dumps(out)) == json.loads(
        (f.HERE / "frequency.json").read_text()
    )
    assert out["positive"] == 222 and out["maximum_ppm_ceiling"] == 987583
    assert len(out["matched"]) == 10
    assert len(set(tuple(r["stations"][1:]) for r in out["matched"])) == 8
    assert len(set(tuple(sorted(r["stations"][1:])) for r in out["matched"])) == 7
    assert sum(min(r["first"]) > 0 for r in out["matched"]) == 5
    for r in out["matched"]:
        assert r["ceiling_ppm"][1] <= 826521 < 997540 <= r["measured_ppm"][0]
        a, p, b = [u / hypot(u, sqrt(3) * v) for u, v in r["directions"]]
        # A second inversion by root finding on the two angle bounds.
        lo, hi = 0, p
        for _ in range(60):
            u = (lo + hi) / 2
            if a * a * (1 - p * p) * (1 - u * u) < (p - u) ** 2 * (b * b - a * a):
                lo = u
            else:
                hi = u
        roof = 1e6 * sqrt((1 - b * b) / (1 - a * a)) / hi
        assert r["ceiling_ppm"][0] < roof < r["ceiling_ppm"][1]


def test_conformal_foil_and_scale():
    # Independent integration with A at 1 and B at 2 in the original chart.
    k = 1 / 9

    def lapse2(r):
        return 1 - k * r * r

    def half_echo(r):
        return sqrt(lapse2(1)) / lapse2(r)

    alpha = 1.1
    impact = sin(alpha) / sqrt(lapse2(1))

    def rate(r):
        return impact / r**2 / sqrt(1 - impact**2 * lapse2(r) / r**2)

    phi = quad(rate, 1, 2)[0]
    beta = asin(impact * sqrt(lapse2(2)) / 2)
    assert alpha > phi + beta
    z = sin(beta) / sin(alpha)
    ceiling = (
        z * (cos(beta) - cos(phi) * cos(alpha)) / (cos(phi) * cos(beta) - cos(alpha))
    )
    q = sin(phi) * sin(alpha) / (cos(beta) - cos(phi) * cos(alpha))
    length = quad(half_echo, 0, 1)[0]
    assert isclose((q * acosh(1 / q) / length) ** 2, k, abs_tol=1e-13)
    for eps in (F(0), F(1, 10)):

        def h(r):
            return 1 + eps * (r * r - 1)

        u = h(2) / (2 * h(1))
        rho = sqrt(lapse2(2) / lapse2(1)) / float(h(2))
        assert isclose(u * rho, z)
        if eps:
            assert isclose(rho, ceiling / 1.3)
            assert u == F(13, 20)
        else:
            assert isclose(rho, ceiling)
            assert u == F(1, 2)
