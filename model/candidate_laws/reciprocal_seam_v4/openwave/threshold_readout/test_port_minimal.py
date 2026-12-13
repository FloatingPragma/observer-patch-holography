"""Use one release histogram to bound both signs of the reciprocal response."""

import json
from pathlib import Path

import numpy as np

from . import port_control as c


def test_release_only():
    raw = json.loads(Path(c.m.__file__).with_suffix(".json").read_bytes())
    assert raw["chart"] == c.m.d.wiring(False)
    assert tuple(c.m.PERIODS) == (440, 420)
    _, r, _, _, hist = c.coefficients(raw["chart"])
    cal = raw["calibration"]
    # The saved second port is (1 + Im U_jj)/2. Its complement is
    # proportional to the release histogram predicted for the +i launch.
    a = 1 - np.array(cal["one_sweep_ports"])[:, 1]
    lines = sorted(cal["lines"], key=lambda line: line["pair"])
    assert [line["pair"] for line in lines] == [[1, 2], [5, 6]]
    y = np.r_[a / a.sum(), lines[0]["population"], lines[1]["population"]]
    eye = np.eye(15)
    h = np.vstack([hist[:15], eye[[1, 2, 5, 6]]])
    # Prove lower bounds on -R440 and +R420 for every consistent mixture.
    for row, zeros, floor, margin in [
        (-r[0], [9, 10], 0.02497, 0.0208),
        (r[1], [11, 12], 0.05039, 0.0462),
    ]:
        basis = np.vstack([h, eye[zeros]])
        d = np.linalg.lstsq(basis.T, row, rcond=1e-10)[0]
        assert min(d[-2:]) > 1
        assert np.max(abs(basis.T @ d - row)) < 1e-8
        assert abs(d[:-2]).sum() < 4130
        assert d[:-2] @ y - 1e-8 > floor
        assert floor - 4130e-6 > margin
        # Check that the nominal endpoint is reachable to arithmetic precision.
        x = np.linalg.lstsq(basis, np.r_[y, 0, 0], rcond=1e-10)[0]
        assert min(x) > -1e-10 and abs(x.sum() - 1) < 1e-10
        assert np.max(abs(h @ x - y)) < 1e-10
        assert abs(row @ x - d[:-2] @ y) < 1e-8


def test_two_histograms_and_weights_leave_the_second_sign_open():
    theta, r, _, _, hist = c.coefficients(c.m.d.wiring(False))
    p = 1 + np.sin(theta)
    p /= p.sum()
    eye = np.eye(15)
    # Hold the smallest population fixed for positivity. Preserve both line
    # differences (thus their weights) and both sharp-location histograms.
    h = np.vstack([hist, eye[1] - eye[2], eye[5] - eye[6], eye[12]])
    direction = (eye - np.linalg.pinv(h, rcond=1e-10) @ h) @ r[1]
    x = p - 0.2 * direction / (r[1] @ direction)
    assert min(x) > 1e-4 and abs(x.sum() - 1) < 1e-10
    assert np.max(abs(h @ (x - p))) < 1e-10
    assert abs(x[1] - p[1]) > 0.006
    assert max(r[0] @ p, r[0] @ x) < -0.5
    assert r[1] @ x < -0.12 and r[1] @ p > 0.077
