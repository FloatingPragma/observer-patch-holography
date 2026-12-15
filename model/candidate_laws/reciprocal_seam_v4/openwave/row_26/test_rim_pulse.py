"""Direct canonical energy, vacuum rim and wrong sign controls."""

import json
from math import pi, sqrt

import pytest
from scipy.integrate import quad

from . import rim_pulse as rim

p = rim.pulse


def canonical(b, d, radius):
    """Flat Cauchy section. Integrate h itself rather than using its primitive."""

    def reduced(r):
        return quad(lambda v: p.odd(v, b) / 2, d - r, d + r, epsabs=1.0e-13)[0]

    def integrand(r):
        u = reduced(r)
        right, left = p.odd(d + r, b), p.odd(d - r, b)
        time = (right - left) / 2
        grad = (right + left) / 2 - u / r
        return (radius**2 - r * r) * (time * time + grad * grad) / 2 + u * u

    value = quad(integrand, 0, radius, epsrel=2e-11, epsabs=1e-14)[0]
    return 4 * pi**2 * value / radius, 4 * pi * reduced(radius) ** 2


@pytest.mark.parametrize("b", p.WIDTHS)
@pytest.mark.parametrize("epoch", rim.EPOCHS)
def test_clipped_balls(b, epoch):
    for a in (1 / 128, 1 / 64):
        row = rim.measure(b, epoch, a)
        m = epoch / sqrt(1 - a * a)
        direct, surface = canonical(b, m - p.M0, m * a)
        assert direct == pytest.approx(row["clock_slope"], abs=1e-10)
        assert surface == pytest.approx(
            4 * pi * a * a * row["scalar_square"], abs=1e-11
        )
        assert row["uncorrected"] > 0.009
        assert abs(row["corrected"]) < 2e-11
        assert direct + pi * surface / 3 - row["improved_stress"] > 0.018
        # Independently infer the surface coefficient from the two bulk tests.
        assert (direct - row["improved_stress"]) / surface == pytest.approx(
            pi / 3, abs=2e-9
        )


@pytest.mark.parametrize("b", p.WIDTHS)
def test_rim_zero_despite_local_stress(b):
    a = 1 / 128
    row = rim.measure(b, p.M0 * sqrt(1 - a * a), a)
    assert row["wald"] == pytest.approx(0, abs=1e-24)
    assert row["improved_stress"] > 0
    assert abs(row["corrected"]) < 2e-11
    assert p.odd(p.M0 * a, b) > 0


def test_saved():
    results = rim.report()["cuts"]
    saved = json.loads(rim.OUT.read_bytes())["cuts"]
    assert len(results) == 16
    for row, expected in zip(results, saved, strict=True):
        assert row == pytest.approx(expected, abs=2e-11, rel=1e-11)
        assert abs(row["corrected"]) < 2e-11
        if row["areal_radius"] == 1 / 16:
            assert row["wald"] == 0
