"""Every clock bin, both orientations and every later tail in the same bound."""

import json
from math import exp

import numpy as np
from flint import arb, ctx

from ..row_27.test_two_port import enclosure
from . import clock_aperture as c


def test_charged_axes_and_shutters():
    obs, gates = c.banks()
    p, q, v = c.readings(obs)
    f, h = c.port.wing(0), c.port.wing(2)
    z = np.vdot(f, h)
    assert abs(v - abs(z)) < 1e-12
    np.testing.assert_allclose(
        (abs(obs[:, 1, 2:]) ** 2 - abs(obs[:, 0, 2:]) ** 2).sum(axis=0),
        [z.imag, z.real],
        atol=1e-13,
        rtol=0,
    )
    np.testing.assert_allclose(p, abs(f) ** 2, atol=1e-13, rtol=0)
    np.testing.assert_allclose(q, abs(h) ** 2, atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        abs(obs[:, 0, :2]) ** 2, abs(obs[:, 1, :2]) ** 2, atol=1e-14, rtol=0
    )
    for k in (0, 1):
        np.testing.assert_allclose(
            c.port.observe(gates, obs[0, :, k], "Y"),
            np.eye(2)[k] / 2,
            atol=1e-13,
            rtol=0,
        )
    rho, eta, mask = c.design(obs)
    target = 1 / (2 * (1 + eta))
    assert abs((p - q) @ mask - eta * ((p + q) @ mask)) < 1e-14
    doc = json.loads(c.OUT.read_bytes())
    assert doc == c.report()
    for label, gain, contrast in (
        ("sharp", 0.016004855, eta),
        ("coherent", target, eta),
        ("first_only", 0.5, 0),
    ):
        for sign, hits in zip((1, -1), doc[label], strict=True):
            assert abs(hits / c.N - gain * (1 + sign * rho * contrast)) < 0.0016
    assert 12 * exp(-2 * c.N * 0.001599**2) < 1e-8


def test_all_bin_bound():
    with ctx.workprec(432):
        f, h = enclosure(0), enclosure(2)
        pairs = list(zip(f, h, strict=True))
        m = [(abs(u) ** 2 + abs(w) ** 2) / 2 for u, w in pairs]
        d = [(abs(u) ** 2 - abs(w) ** 2) / 2 for u, w in pairs]
        # Cauchy-Schwarz and AM-GM bound both omitted overlap and imbalance.
        assert abs(1 - sum(m)) < arb("1e-20")
        v = abs(sum(u.conjugate() * w for u, w in pairs)) + arb("0 +/- 1e-20")
        eta = ((1 - v**2) * 16 / 7).sqrt()
        assert arb(".69620140") < eta < arb(".69620141")
        for sign, j, bound in ((1, 13, ".016004856"), (-1, 14, ".00589674")):
            k = m[j - 1] / (eta * m[j - 1] - sign * d[j - 1])
            assert k > 0
            dual = sum(
                arb(0).max(a + k * (sign * b - eta * a))
                for a, b in zip(m, d, strict=True)
            )
            assert dual + (1 + k) * arb("1e-20") < arb(bound)
        frac = sum(d[j] - eta * m[j] for j in (5, 8)) / (eta * m[12] - d[12])
        assert arb(".24295345") < frac < arb(".24295347")
        assert m[5] + m[8] + frac * m[12] > arb(".016004854")


def test_constant_shutter_at_one_common_depth():
    from fractions import Fraction as F

    x = [F(i, 64) ** 2 for i in (47, 48, 49)]
    y = F(3, 5)
    # All three ellipsoids reach this depth with the same v, all rho < 1.
    with ctx.workprec(432):
        f, h = enclosure(0), enclosure(2)
        v = abs(sum(u.conjugate() * w for u, w in zip(f, h, strict=True)))
        assert arb(".887") < v + arb("0 +/- 1e-20") < arb(".888")
    assert x[2] < y < x[0] / F(888, 1000) ** 2
    assert x[2] < F(887, 1000) ** 2
    # Select a single mask at R=3/4 and leave it unchanged on either side.
    d = 1 - x[1]
    weight = (x[2] - x[1]) / (x[2] - x[0])
    a, b, c = [d / (t + d - y) ** 2 for t in x]
    err = weight * a + (1 - weight) * c - b
    assert F(28275, 10**6) < err < F(28276, 10**6)
