"""Incoming field recovery and a control for a relative gain error."""

import json

import pytest
import sympy as sy

from . import rail_incoming as ri


def test_replay():
    assert json.loads(json.dumps(ri.make())) == ri.read("rail_incoming")


def test_null_support():
    # Flat and curved choices give clear separation from outgoing arguments.
    for b, x in [
        (ri.SURFACE, ri.INTERIOR),
        (3 * sy.log(4), 3 * sy.log(sy.Rational(3, 2))),
    ]:
        assert 2 * b > 7 + ri.WIDTH
        assert min(abs(k + ri.OFFSET - 2 * x) for k in range(-14, 15)) > ri.WIDTH
    for C, h in [(sy.Rational(8, 45), 0), (sy.Rational(17, 45), sy.Rational(1, 9))]:
        assert 3 * (2 * C + sy.Rational(1, 10**5)) + 1 < sy.Rational(33, 10)
        assert ri.incoming(ri.pulse(0), C, h) == [-1, -C, 384 - 3 * C * C + h]


def test_relative_response_needed():
    C = sy.Rational(17, 45)
    h = sy.Rational(1, 9)
    a, b, c = ri.incoming(ri.pulse(0), C, h)
    assert ri.calibrate([11 * a, 11 * b, 11 * c]) == (
        h,
        sy.Rational(45, 17),
        sy.Rational(8, 17),
    )
    # A single misregistered quadrupole reads the flat alternative.
    assert ri.calibrate([a, b, c - h]) == (0, sy.Rational(45, 17), 1)
    with pytest.raises(ValueError, match="outside"):
        ri.calibrate([a, b, c + 1])
    with pytest.raises(ValueError, match="monopole"):
        ri.calibrate([0, b, c])


def test_independent_incoming_operators():
    f, u, v, C, h = sy.symbols("f u v C h")

    # Apply -d/db + l C before fixing the screen.
    def deriv(z):
        return sy.diff(z, f) * u + sy.diff(z, u) * v + sy.diff(z, C) * (h - C**2)

    y0 = -f
    y1 = -deriv(y0) + C * y0
    y2 = -deriv(y1) + 2 * C * y1
    assert sy.expand(y2 - ri.incoming([f, u, v], C, h)[2]) == 0


@pytest.mark.parametrize("h", list(ri.CHARTS.values()))
def test_single_detector(h):
    C = ri.normal(h, ri.SURFACE)
    y = [ri.incoming(ri.pilot(t), C, h)[2] for t in (-1, 0, 1)]
    for g in [sy.Rational(1, 99), -55, 7]:
        assert ri.same_probe([g * a for a in y]) == (g, C, h)
    u, v = ri.tolerance(y)
    assert u < h < v and v - u < sy.Rational(72, 10**6)
    # Unmatched gain changes just the middle record.
    assert ri.same_probe([y[0], y[1] * sy.Rational(999, 1000), y[2]])[2] != h
    with pytest.raises(ValueError, match="no pulse"):
        ri.same_probe([sy.S.Zero] * 3)


def test_reciprocal_control():
    import numpy as np

    lags = [
        ri.decode(m)[list(ri.ACTIVE), list(ri.ACTIVE)]
        for m in ri.read("rail_caps")["responses"]
    ]
    ratio = sy.Rational(2) * (sy.Rational(12, 15)) ** 11
    for t in [3, 4]:
        residual = ratio * (lags[t + 1] - lags[t - 1]) - lags[t + 2] + lags[t - 2]
        assert np.min(np.linalg.eigvalsh(np.array(residual, dtype=float))) > 0.29
    for t in [5, 6, 7]:
        assert np.min(np.linalg.eigvalsh(np.array(lags[t - 4], dtype=float))) > 0.79
    # A genuine isolated signal has the required odd ratio in both charts.
    for h in ri.CHARTS.values():
        C = ri.normal(h, ri.SURFACE)

        def signal(i, C=C, h=h):
            return ri.incoming(ri.pilot(i), C, h)[2]

        assert signal(-4) == 0 and signal(2) - signal(-2) == ratio * (
            signal(1) - signal(-1)
        )
        assert signal(1) != signal(-1)
