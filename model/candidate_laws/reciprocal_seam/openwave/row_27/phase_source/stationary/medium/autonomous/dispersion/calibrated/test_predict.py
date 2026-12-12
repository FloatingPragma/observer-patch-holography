"""Verify calibrated reconstruction, endpoints and ability to miss an altered line."""

import json
from itertools import product

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.dispersion.calibrated import (
    predict as p,
)


def test_clock_endpoints():
    obj = p.run()
    calibration = json.loads(p.CLOCK.read_bytes())
    np.testing.assert_allclose(obj["samples"], calibration["transfer"][1:3], atol=1e-14)
    a = calibration["a"]
    np.testing.assert_allclose(obj["lines"], [-8 * a * a, 4 * a * (1 - a)], atol=1e-13)
    for s, i, j in product((p.d.LO, p.d.HI), (-1, 1), (-1, 1)):
        x, y = (float(s) + 1) / 2, (float(s) - 1) / 2
        z = np.array(obj["samples"]) + 4e-5 * np.array([i, j])
        matrix = np.sin(np.outer([1, 2], [x, y]))
        cx, cy = np.linalg.solve(matrix, z) / [x, y]
        r = -cx / cy
        m = np.array([p.d.instrument(b, [x, y])[1] for b in p.d.BANDS]) @ [0, -r, 1]
        for key, value in dict(
            clock_det=np.linalg.det(matrix),
            ratio=r,
            difference=m[1] - m[0],
            alpha=m[0] / (m[1] - m[0]),
        ).items():
            lo, hi = obj["bounds"][key]
            assert lo < value < hi


def test_held_and_controls():
    obj = p.run()
    assert obj["amplification"] < 3.57
    assert 1 + 2 * obj["bounds"]["alpha"][1] < 3.57
    for row in obj["records"].values():
        for key in ("arrival_fit", "first_band_fit", "control"):
            fit = row[key]
            expected = 1e-5 if key == "control" else 0.0
            assert abs(fit["common"] - expected) < 1e-14
            assert max(abs(np.array(fit["errors"]))) < 1e-14
        assert row["calibration_error"] < 2e-8
    # An additional X line is dispersive, even though the two arrivals
    # alone yield a nonzero apparent common coefficient.
    clock = json.loads(p.CLOCK.read_bytes())
    matrix = np.vstack(
        [p.d.instrument(b, [clock["X"], clock["Y"]]) for b in p.d.BANDS]
    )[[1, 3, 0, 2]]
    obs = np.array(obj["records"]["source"]["observed"])
    bad = p.solve(np.array(obj["shape"]), obs + matrix[:, 1] * 1e-5)
    assert bad["common"] > 9e-6
    assert min(abs(np.array(bad["errors"]))) > 1e-8
