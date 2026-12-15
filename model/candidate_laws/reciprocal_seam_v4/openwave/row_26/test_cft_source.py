"""Independent surface norm, proper slice and finite-aperture checks."""

import json
from math import pi, sqrt

import numpy as np
from scipy.integrate import quad

from . import cft_source as c


def test_clock_variance_and_linear_drive():
    # The two pieces of the fractional Sobolev norm inside [-1,1]
    # and with one argument outside. Include both orders.
    a = 0.75
    inside = quad(lambda x: quad(lambda y: a**2 * (x + y) ** 2, -1, 1)[0], -1, 1)[0]
    tail = (
        2
        * quad(lambda x: a**2 * (1 - x * x) ** 2 * (1 / (1 + x) + 1 / (1 - x)), -1, 1)[
            0
        ]
    )
    assert abs(c.LENGTH**2 * (inside + tail) / (8 * pi**2 * c.DELTA**2) - 1) < 1e-14

    # Independently integrate a shifted unit normal for a finite trial.
    def prob(t):
        offset = sqrt(t) * c.LENGTH * 64
        return quad(
            lambda z: np.exp(-0.5 * z * z)
            * (1 + np.cos(z + offset))
            / 2
            / sqrt(2 * pi),
            -10,
            10,
        )[0]

    dt = 1e-4
    slope = (-3 * prob(0) + 4 * prob(dt) - prob(2 * dt)) / (2 * dt)
    assert abs(slope - c.SLOPE * 64**2) < 1e-10


def test_common_time_static_slices():
    for b in c.pulse.WIDTHS:
        for x in (1 / 128, 1 / 64, 1 / 32, 1 / 16):
            for epoch in (0.496, 0.504):

                def density(a):
                    q = sqrt(1 - a * a)
                    m = epoch / q
                    tt, tr, rr = c.pulse.radial(m - c.CENTRE, m * a, b)
                    return (
                        4 * pi * a * a * m**4 * (tt + 2 * a * tr + a * a * rr) / (q * q)
                    )

                expected = quad(density, 0, x, epsabs=1e-11, epsrel=1e-11)[0]
                cut = c.interior(epoch / sqrt(1 - x * x), x, b)
                assert abs(cut["energy"] - expected) < 1e-8, (cut, expected)


def test_receipt_and_shell_predictions():
    fresh = c.report()
    saved = json.loads(c.OUT.read_bytes())
    assert fresh["reference_sha256"] == saved["reference_sha256"]
    for arm, old in zip(fresh["arms"], saved["arms"], strict=True):
        assert arm["frozen"] == 0
        assert max(abs(r["rim"]) for r in arm["crossing"]) > 0.1
        assert 0.96 < arm["smoothed_energy"] / arm["energy"] < 1
        np.testing.assert_allclose(
            arm["guide_compactness"], old["guide_compactness"], atol=1e-10
        )
        for row, meas in zip(arm["sampler"], arm["guide_compactness"], strict=True):
            x = row["radius"]
            assert row["bit_slope"] < 0
            assert row["coherent_control"] < 1e-10
            assert abs(x * row["compactness"] / arm["smoothed_energy"] - 1) < 1e-7
            assert abs(meas / row["compactness"] - 1) < 0.001
