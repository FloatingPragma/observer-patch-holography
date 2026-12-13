"""Audit the phase-independent launch comparison on the same negative reports."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from . import guide, launch, weigh

RECORD = json.loads(Path(launch.__file__).with_suffix(".json").read_bytes())


def test_launch_floor_with_counts_and_an_independent_fourier_sum():
    check(launch.read(), RECORD)
    assert RECORD["electron_rest_energy"] is None
    t = np.arange(21)*(2*pi/21)
    k = np.arange(1, 21)
    grid = np.fft.fft(t)/21
    coeff = ((21-k)*grid[1:]+1j)/21
    for run in RECORD["panels"]:
        bounds = launch.decode(run["returns"], run["windows"])
        joint = np.asarray(run["both_occupied"])
        observed = np.asarray(run["returns"])/launch.TRIALS
        window = np.asarray(run["windows"])/launch.TRIALS
        assert np.max(abs(joint-observed)) < launch.RADIUS
        assert np.max(abs(window-run["charge_in_window"])) < launch.RADIUS
        adverse = np.sqrt(observed+launch.RADIUS)
        comparison = np.mean(t)-2*np.sum(abs(coeff)*adverse)
        assert 1.62 < bounds["opening"] < comparison < bounds["opening"]+1e-5
        for lower, p in zip(bounds["prepared"], window, strict=True):
            assert .072 < lower < 4*(1-sqrt(p+launch.RADIUS))/30
        assert bounds["nominal_opening_ev"] > 3.97e27


def test_the_return_question_includes_both_orientations_and_both_collars():
    layers = json.loads(Path(weigh.__file__).with_suffix(".json").read_bytes())["layers"]
    for row in RECORD["panels"]:
        f = row["field"]
        device = guide.Guide(layers, f)
        source = weigh.strict(f)
        v = source.copy()
        for p in row["both_occupied"]:
            device.advance(v)
            assert abs(np.vdot(source, v))**2 <= p + 1e-13
            assert np.isclose(np.sum(abs(v[98:100, 98:100])**2), p, rtol=0, atol=1e-13)
        assert abs(np.vdot(source, v))**2 < p-1e-8


def test_loss_or_perfect_return_cannot_force_a_positive_floor():
    n = launch.TRIALS
    result = launch.decode([n]*20, [n]*2)
    assert result["opening"] == 0 and result["prepared"] == [0, 0]
    with pytest.raises(ValueError):
        launch.decode([n]*19, [n]*2)
    for invalid in (n+1, -1, 0.0, False):
        with pytest.raises(ValueError):
            launch.ceiling(invalid)
