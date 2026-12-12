"""Independently check the release decoder, period control and rounded record."""

from fractions import Fraction as Q
import json
import numpy as np
import pytest

from . import read, rounded


def test_calibration_and_full_ledger():
    assert read.record() == json.loads((read.HERE / "record.json").read_bytes())


def test_rounded_replay():
    assert rounded.record() == json.loads((read.HERE / "rounded.json").read_bytes())


def test_one_mode_and_silence():
    # Two faces separated by one seam with equal weights 1: m=2/9.
    m = Q(2, 9)
    p = [-m, Q(1)]
    cols = [{0: 1}, {0: -1}]

    def pulse(face):
        return [a for (a,) in read.loop.readbacks(cols, [Q(1)] * 2, {face: 1}, [0], 50)]

    trace = pulse(1)
    echo = pulse(0)[:3]
    assert read.calibrate(echo, p) == [1, m - 2, 1]
    for lag in (0, 1, 18, 47):
        assert read.decode(trace[lag : lag + 2], p, 1, 50)[:2] == (lag, Q(1, 2))
    with pytest.raises(ValueError):
        read.decode([0, 0], p, 1, 50)
    with pytest.raises(ValueError):
        read.decode(trace[45:47], p, 1, 44)
    echo[-1] += Q(1, 1000)
    with pytest.raises(AssertionError):
        read.calibrate(echo, p)


def test_period_control():
    # Outside the corner condition: m=1 gives the exactly periodic mode.
    cols = [{0: 1}, {0: -1}]
    y = [a for (a,) in read.loop.readbacks(cols, [Q(2, 9)] * 2, {1: 1}, [0], 13)]
    assert y[:6] == y[6:12] == [-1, 0, 1, 1, 0, -1]
    # Reversing the signed launch trades a half-period against its age.
    assert y[:2] == [-v for v in y[3:5]]


def test_cube_certificates():
    # Compare with all four vertices on a tiny independent example.
    c = np.array([[4, 1], [-1, 4], [3, -2]], dtype=np.int64)
    obs = c[:, 1]
    recovered, loss = rounded.check(c, obs, 0)
    assert recovered.tolist() == [0, 1]
    assert 0 < loss <= min(max(abs(c @ z - obs)) for z in [[0, 0], [1, 0], [1, 1]])
    outside = obs + 100
    assert rounded.check(c, outside, 1)[0] is None
