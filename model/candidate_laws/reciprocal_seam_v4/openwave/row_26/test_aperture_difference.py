"""Finite sign trials, a second propagation schedule and an independent metric check."""

import json

import numpy as np
import pytest
from scipy.integrate import quad

from . import aperture_difference as f
from . import paired_tide as p


def test_two_apertures_and_independent_midpoint():
    record = json.loads(f.OUT.read_text())
    for shared, old in zip((False, True), record["probes"], strict=True):
        data = f.contrast(shared)
        slopes = data["slopes"]
        np.testing.assert_allclose(slopes, old["slopes"], atol=1e-9, rtol=1e-10)
        for cut, clip in zip(data["spherical"], [slopes[:-1], slopes], strict=True):
            assert cut["margin"] > 0
            assert cut["mid"] > f.label(f.EMIT)
            assert cut["mean"] == pytest.approx(np.mean(clip), abs=5e-12)
        assert abs(slopes[f.EMIT - f.FIRST]) < 2e-10
        assert data["difference"] == pytest.approx(data["clock_bin"], abs=5e-12)
        # Independent contraction by meeting the two insertions at the midpoint.
        key = "shared" if shared else "third"
        other = json.loads(p.OUT.read_text())["pairs"][0][key]["z_slope"][1]
        assert slopes[-1] * f.label(f.LAST) == pytest.approx(other, abs=3e-10)


def test_tide_and_finite_floor():
    raw = json.loads(f.OUT.read_text())
    a = raw["trigger"]
    lo, hi = raw["window"]

    def integrand(t):
        r = (t - a) / (t + a)
        return 2 * (1 - r**2) / (t * r**3)

    assert quad(integrand, lo, hi)[0] == pytest.approx(
        raw["prediction_per_mass"], abs=1e-13
    )
    assert 1.90 < raw["leakage_floor_per_mass"] < 1.91
    for data in raw["probes"]:
        w = [2 * x["radius"] for x in data["spherical"]]
        z = [x["mean"] for x in data["spherical"]]
        assert abs(data["difference"]) <= sum(w) * max(abs(s) for s in z)
        # A time-ordered truncation would not be an angular average of
        # the original operator. Apply the same cut to both before subtraction.
        trial = np.asarray(data["slopes"]).copy()
        trial[: f.EMIT - f.FIRST] = 0
        altered = f.shell(f.LAST, trial)
        assert abs(altered["mean"] - z[1]) > 1e-6
