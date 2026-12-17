"""Verify the finite clock bound from a separate radial quadrature."""

import json
from itertools import product
from math import prod, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from . import radar as r


@pytest.mark.parametrize("name", r.EXAMPLES)
def test_one_clock(name):
    record = json.loads(r.OUT.read_bytes())
    assert record["time_tick"] == float(r.TICK)
    assert record["midpoint_stride_ticks"] == r.STRIDE
    arm = record["cases"][name]
    m, l, h = r.EXAMPLES[name]
    assert tuple(arm["inputs"]) == (m, l, h)
    data = arm["delta_rho_ticks"]
    assert len(data) == 5 * r.PER_MARK
    np.testing.assert_allclose(
        np.cumsum(data), np.cumsum(r.mirror(m, l, h)), rtol=0, atol=1.0
    )
    assert all(0 < q < r.STRIDE for q in data)
    # No held return or supplied parameters passed to the estimator.
    x, p, ex, ep = r.observe(data[: 4 * r.PER_MARK])
    result = r.identify(data[: 4 * r.PER_MARK])
    for key, val in result.items():
        if val is None:
            assert arm["result"][key] is None
        else:
            np.testing.assert_allclose(arm["result"][key], val, atol=1e-10, rtol=0)

    def lapse(a):
        return 1 - 2 * m / a - l * a * a - 2 * h * a

    n = sqrt(lapse(1))

    def radial(a):
        return quad(
            lambda b: n / (lapse(b) * sqrt(1 - lapse(b) / 1.6)), 1, a, epsabs=1e-13
        )[0]

    def radius(t):
        return brentq(lambda a: radial(a) - t, 1, 4, xtol=1e-14)

    times = np.arange(len(data) + 1) * float(r.STEP)
    rs = [radius(t) for t in times]
    rho = [quad(lambda z: n / lapse(z), 1, a, epsabs=1e-13)[0] for a in rs]
    np.testing.assert_allclose(
        np.cumsum(data) * float(r.TICK), rho[1:], atol=float(r.TICK), rtol=0
    )
    assert float(sum(data) * r.TICK) == arm["result"]["actual_range"]
    xs = []
    for i, (s, w) in enumerate(zip(x, p, strict=True)):
        a = rs[i * r.PER_MARK]
        xs.append((a - 1) * n / 1.6)
        assert abs(xs[-1] - float(s)) <= float(ex)
        assert abs(lapse(a) / 1.6 - float(w)) <= float(ep)
    for j, (lo, hi) in enumerate(r.bound(x, p, ex, ep)):
        exact = (2 * m * n / 1.6**2) / prod(s + n / 1.6 for s in xs[j : j + 4])
        assert float(lo) <= exact <= float(hi)
    if m:
        assert result["sign"] == np.sign(m)
        np.testing.assert_allclose(result["ratios"], (m, l, h), atol=1.1e-5, rtol=0)
        assert abs(result["held_range"] - rho[-1]) < 4e-6
    else:
        assert result["sign"] is None and "ratios" not in result


def test_precision_and_registration():
    raw = r.mirror(*r.EXAMPLES["opposite"])
    with pytest.raises(ValueError):
        r.identify(raw)
    # Less precise timing should lose the sign in an otherwise identical arm.
    lo, hi = r.bound(*r.observe(raw[: 4 * r.PER_MARK], delta=r.F(1, 2**20)))[0]
    assert lo < 0 < hi
    for i, j in product((0, 1, 2), repeat=2):
        if i < j:
            assert (
                r.bound(
                    [r.F(0), r.F(1), r.F(2), r.F(3)],
                    [r.F(1, i + 1 + k) + j * k * k for k in range(4)],
                    0,
                    0,
                )[0][1]
                < 0
            )


def test_spatial_warp_and_transverse_control():
    # Keep the radial metric exactly, relabel r=3R/4+1/(4R) on R>=1.
    # F=1-.04r has no compact term in the reciprocal completion.
    # In the alternative power profile the angular radius is R.
    for a in [1.1, 1.5, 2.0, 3.0]:
        b = (2 * a + sqrt(4 * a * a - 3)) / 3
        assert b > a
        assert abs((1 - 0.04 * a) - (1 - 0.03 * b - 0.01 / b)) < 1e-14
        # For a radial pencil, D/b is proportional to integral dr/R^2.
        alt = b * quad(lambda z: (0.75 - 0.25 / z**2) / z**2, 1, b)[0]
        standard = a * quad(lambda z: 1 / z**2, 1, a)[0]
        assert abs(standard - (a - 1)) < 1e-14
        assert alt < standard
