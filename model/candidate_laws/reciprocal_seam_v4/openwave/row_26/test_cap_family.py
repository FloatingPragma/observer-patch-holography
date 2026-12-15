"""Independent raw angular means and an interval certificate over direction errors."""

import json
from math import asin, sqrt

from flint import arb, ctx
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_legendre

from ...runner import check
from . import cap_family as c


def test_direct_angular_scores():
    receipt = c.report()
    check(receipt, json.loads(c.OUT.read_bytes()))
    weights = np.array(
        [[1, 2, 3, 4], [1, 4, 3, 0], [1, 0, 0, 0], [1, 2, 3, 0], [1, 2, 0, 0]]
    )
    weights = weights / weights.sum(axis=1, keepdims=True)

    def means(f):
        return weights @ np.array(
            [
                quad(
                    lambda s: d * s ** (d - 1) * f(s), 0, 1, epsabs=1e-12, epsrel=1e-12
                )[0]
                for d in range(1, 5)
            ]
        )

    def changes(a):
        return a[[0, 1, 3]] - a[[2, 2, 4]]

    for j in range(3):
        np.testing.assert_allclose(
            changes(means(lambda s: eval_legendre(j + 1, 2 * s - 1))),
            c.DELTA[:, j],
            rtol=0,
            atol=1e-12,
        )
    da, dv, h = c.survey(1, 1, 1)
    area = means(lambda s: s)
    angle = means(lambda s: 2 * sqrt(s * (1 - s)))
    mix = np.array([[10 / 27, 16 / 27, 1 / 27, 0, 0], [0, 0, 0, 2 / 3, 1 / 3]])
    np.testing.assert_allclose(da, changes(area), rtol=0, atol=1e-12)
    np.testing.assert_allclose(
        dv,
        changes(means(lambda s: (asin(sqrt(s)) - sqrt(s * (1 - s))) / 2)),
        rtol=0,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        h[[0, 2]], (mix @ angle) / (mix @ area), rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(
        c.Z, changes(weights @ np.log([1, 2, 3, 4])), rtol=0, atol=1e-14
    )
    np.testing.assert_allclose(
        receipt["entropy"][:2], np.log([2, 3]), rtol=0, atol=2e-13
    )
    assert 0.003216 < receipt["pair_excess"] < 0.003217
    assert 0.875 < receipt["alpha"] < 0.876 and 5.541 < receipt["beta_v"] < 5.542


def test_universal_gap_for_no_reversals():
    # t=mean cos(error), x=mean P2. Jensen and cos²<=cos eliminate boxes.
    # Since mean P3<=t, substituting t in R_S gives a lower bound.
    with ctx.workprec(96):
        p = arb.pi()
        a, b = arb(2).log(), arb(3).log()
        zs, zm, zp = a + 3 * b / 10, a / 2 + 3 * b / 8, b / 2 - a / 3
        v1, v2, v3 = 3 * p / 32, 5 * p / 128, 7 * p / 512

        def cover(i, j, k):
            r = 2.0 ** (-k - 1)
            t = arb((2 * i + 1) * r, r)
            x = arb(-0.5 + (2 * j + 1) * 1.5 * r, 1.5 * r)
            if 2 * x + 1 > 3 * t or 3 * t * t > 2 * x + 1:
                return
            h3 = p / 2 * (1 - 17 * x / 432) / (1 + 307 * t / 810)
            h2 = p / 2 * (1 - x / 48) / (1 + 17 * t / 54)
            sm = (137 / (300 * zs) - 17 / (48 * zm)) * t * (0.5 - h3 * v1) - h3 * (
                (11 / (100 * zs) - 3 / (80 * zm)) * v2 * x + 2 * v3 * t / (175 * zs)
            )
            cp, cm = 5 / (36 * zp), 17 / (48 * zm)
            pm = t * ((cp - cm) / 2 - (cp * h2 - cm * h3) * v1) - v2 * x * (
                h2 / (20 * zp) - h3 * 3 / (80 * zm)
            )
            if sm * 20000 > 1 or abs(pm) * 20000 > 1:
                return
            assert k < 12
            for ii in (2 * i, 2 * i + 1):
                for jj in (2 * j, 2 * j + 1):
                    cover(ii, jj, k + 1)

        cover(0, 0, 0)


def test_tuned_controls():
    t, x, y = c.tuned_control()
    assert 3 * t + 5 * abs(x) + 7 * abs(y) < 0.25
    # Minimum derivative of twice the reporting density, as a function of cosine.
    assert y > 0 and 3 * t - 10.5 * y - (15 * x) ** 2 / (210 * y) > 0.045
    np.testing.assert_allclose(c.ratio(t, x, y), 1 / 895.32581947, rtol=0, atol=1e-12)
    # A single tilt can fit a free common volume coefficient but fails measured radial gains.
    v = 0.5010077653370716
    moment = [eval_legendre(k, v) for k in range(1, 4)]
    da, dv, _ = c.survey(*moment)
    np.testing.assert_allclose(
        31.19248754855 * da - 38.86173653005 * dv, c.Z, rtol=0, atol=1e-11
    )
    assert np.ptp(c.ratio(*moment)) > 0.001
