"""Check the station clocks by integrating the line element at reception."""

from fractions import Fraction as F
import json
from math import asin, atanh, cosh, isclose, log, pi, tanh

import pytest
from scipy.integrate import quad

from . import clock_transfer as c


def test_two_affine_clocks_and_delay():
    sends = (-2.0, 0.1, 3.5)
    for rate in (0.3, 0.8, 1.0, 2.0):
        for delay in (0.0, 1.5):
            arrivals = [rate * (s + delay) + 3 for s in sends]
            assert c.transfer(sends, arrivals) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        c.transfer(sends, [2, 2, 3])
    with pytest.raises(ValueError):
        c.receive([-0.5, 0, 1], 0.2)


def test_flat_proper_intervals():
    for d in (0.15, log(2), 1.4):
        for sends in ((-0.8, 0, 0.8), (-0.97, -0.3, 0.4), (0.1, 0.8, 0.87)):
            eta = [2 * atanh(x) + d for x in sends]
            times = [quad(lambda u: 1 / (cosh(d) + cosh(u)), eta[0], y)[0] for y in eta]
            b = c.receive(sends, d)
            for x, y in zip(times, b, strict=True):
                assert abs(x - (y - b[0])) < 1e-12
            ratio = c.transfer(sends, times)
            assert ratio > 1
            assert isclose(
                c.transfer([3 * x - 1 for x in sends], [0.5 * x + 2 for x in b]), ratio
            )
            # A static map through the first two pairs fails on the third.
            predicted = times[1] * (sends[2] - sends[0]) / (sends[1] - sends[0])
            assert predicted > times[2]
    # Shrinking spans close to the future tip lose a uniform margin.
    a = (0.99, 0.995, 0.999)
    assert 1 < c.transfer(a, c.receive(a, log(2))) < 1.002


def test_exact_margin():
    # exp(-.04)>1-.04. Thus z=.8*tanh(log(2)-.02) exceeds this rational.
    z = F(4, 5) * F(71, 121)
    # Positive partial sum bounds -log(1-z) below, odd alternating sum
    # bounds log(1+z) above.
    lower = sum(z**i / i for i in range(1, 16))
    upper = sum((-1) ** (i + 1) * z**i / i for i in range(1, 16))
    scale = F(21, 19) ** 2
    assert lower / upper / scale > F(134, 100) > F(123, 100) > scale
    gates = c.gates(log(2), 0.02, 0.05)
    assert gates["flat_lower"] > 1.348 and gates["static_upper"] < 1.222
    loose = c.gates(log(2), 0.02, 0.10)
    assert loose["flat_lower"] < loose["static_upper"]


def test_static_countercontrol_and_receipt():
    d = log(2)
    points = (0.0, d / 2, d)
    for x in points:
        assert c.lapse(x, points, 1) == c.lapse(x, points, 0)
    assert c.lapse(d / 4, points, 1) > c.lapse(d / 4, points, 0)
    exact = 2 * pi * (asin(tanh(d)) - tanh(d) / cosh(d))
    assert abs(c.volume(d, 0) - exact) < 1e-7
    assert c.volume(d, 1) > exact + 0.004
    assert abs(c.volume(d, 1) - c.volume(d, 1, 8192)) < 1e-7
    saved = json.loads(c.OUT.read_bytes())
    assert saved["comparison"] == ["centre", "twinA"] and saved["group"] == 4077605815
    assert saved["measured_timestamps"] is None
    actual = c.report()
    data, predicted = saved.pop("conditional"), actual.pop("conditional")
    assert saved == actual and data.keys() == predicted.keys()
    for a, b in zip(data.pop("stationary"), predicted.pop("stationary"), strict=True):
        assert a == pytest.approx(b, abs=1e-12, rel=0)
    for key in data:
        assert data[key] == pytest.approx(predicted[key], abs=1e-12, rel=0)
