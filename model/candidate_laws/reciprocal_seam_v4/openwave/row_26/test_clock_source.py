"""Check the interior bound without a measured surface compactness."""

import json
from math import exp, log, sqrt

from scipy.integrate import quad
from scipy.special import beta

from . import clock_source as m
from ...runner import check


def test_replay_and_margins():
    record = m.run()
    assert record == json.loads(m.OUT.read_bytes())
    check(m.source.run(), json.loads(m.source.OUT.read_bytes()))
    for n, volume, cap, gap in [
        (25, "1.22895", "1.20014", ".13347"),
        (50, "1.11968", "1.11400", ".02976"),
    ]:
        bound = m.ceiling(n, m.F(129, 128))
        assert bound < m.F(cap)
        assert 3 * m.F(n - 1, n) * (1 - (bound / m.F(volume)) ** 2) > m.F(gap)


def test_variation_kernel():
    for p in (2, 24, 49):
        base = 3 / p * beta(3 / p, 0.5)
        assert 1 < base < 1 + 6 * log(2) / p
        for t in (0.65, 0.8, 0.97, 0.995, 0.9999):
            weight = quad(
                lambda x: 3 * x * x * ((x / t) ** p - x**p) / (1 - x**p) ** 1.5, 0, t
            )[0]
            a = sqrt(1 - t**p)
            assert 0 < weight < 6 / p * a / (1 + a) < 3 / p


def test_constant_lapse_and_fractional_tension():
    # f=1-d x^p and N constant imply x²u=(1+p)d x^p, x²v=-d x^p.
    # The interior pointwise integration is exact before dropping the rim term.
    for p in (24, 49):
        for d in (0.8, 0.9999):
            volume = quad(lambda x: 3 * x * x / sqrt(1 - d * x**p), 0, 1)[0]
            assert volume < m.ceiling(p + 1, m.F(1))
            for x in (0.5, 0.99):
                assert abs(1 - d * x**p - ((1 - d) * x**p + 1 - x**p)) < 1e-14
    # A stronger tension can pass both clock and volume thresholds while
    # satisfying u+v>=0 everywhere. Only an interior comparison is needed.
    assert quad(lambda x: 3 * x * x / sqrt(1 - 0.8 * x**4), 0, 1)[0] > 1.22895


def test_same_clock_and_volume_in_positive_mass_control():
    example = m.run()
    data = m.source.run()["controls"]
    b, k = data["radial_scale"], data["clock_power"]
    a = data["log_ratio"]
    assert exp(a) < 129 / 128
    x = 0.8
    f = (1 + b * x * x) ** -2
    time = 1 - f + 4 * b * x * x / (1 + b * x * x) ** 3
    radial = f - 1 + 2 * k * a * x**k * f
    assert time + radial > 0
    for row in example["comparisons"].values():
        n = row["n"]
        assert data["volume_ratio"] > row["volume_lower"]
        assert -(radial + time / n) > row["required_sup_negative_radial_gt"]
