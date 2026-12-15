"""Test bright-mode phase and gain calibration independently of the angle inversion."""

import json
from math import sqrt

import numpy as np

from . import phase_lock as f


def test_one_extra_sign():
    data = f.record()
    old = json.loads(f.OUT.read_bytes())
    k, h = f.e.group(12, "CD")
    c, t = f.e.group(12, "C")
    k, c, h = [np.asarray(x, complex) for x in (k + h / 3, c + t / 3, h)]
    _, u = np.linalg.eigh(k)
    v = np.array(data["common_launch"][0]) + 1j * np.array(data["common_launch"][1])
    np.testing.assert_allclose(
        abs(u[:, 2:].conj().T @ v) ** 2, data["squared_overlap"], atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(c @ v, data["bright_C"][-1] * v, atol=1e-13)
    assert np.linalg.norm(h @ u[:, :2]) < 1e-14
    assert np.linalg.eigvalsh(h).max() < 1e-14 and abs(np.trace(h) + 33 / 256) < 1e-14
    meter = json.loads(f.meter.OUT.read_bytes())
    ref = data["calibrated"]
    np.testing.assert_allclose(ref["CD_holdout"], meter["cd"], atol=1e-14)
    for name, phase in (("calibrated", 1), ("highest_phase_flipped", -1)):
        obs = data[name]
        turn = np.eye(5) + (phase - 1) * np.outer(u[:, 4], u[:, 4].conj())
        assert np.linalg.norm(turn.conj().T @ k @ turn - k) < 1e-14
        y = turn @ v
        assert abs(obs["C_D"][0] - np.vdot(y, c @ y)) < 1e-14
        assert abs(obs["CD_reference"] - ref["CD_reference"]) < 1e-14
        for key in obs:
            np.testing.assert_allclose(obs[key], old[name][key], atol=1e-13, rtol=0)
    flip = data["highest_phase_flipped"]
    assert ref["C_D"][0] - flip["C_D"][0] > 0.16
    assert flip["slope"] - ref["slope"] > 0.016


def test_gain_and_resolution():
    data = json.loads(f.OUT.read_bytes())
    k, h = f.e.group(12, "CD")
    _, u = np.linalg.eigh(np.asarray(k + h / 3, complex))
    v = np.array(data["common_launch"][0]) + 1j * np.array(data["common_launch"][1])
    # The five separate eigenmode launches, normalized, all pass.
    turn = np.eye(5) + 9 * np.outer(u[:, 2], u[:, 2].conj())
    columns = turn @ u
    np.testing.assert_allclose(
        columns / np.linalg.norm(columns, axis=0), u, rtol=0, atol=1e-13
    )
    y = turn @ v
    y /= np.linalg.norm(y)
    assert f.meter.read(y, y)[1, 2] < data["bright_C"][-1] - 0.07
    width = np.ptp(json.loads(f.meter.OUT.read_bytes())["weights"])
    deficit = 1e-8
    err = sqrt(deficit / ((0.199 - deficit) * 0.0092))
    assert 4 * err * width * 33 / 256 < 0.00277


def test_eigenmode_calibration():
    k0, h = f.e.group(12, "CD")
    vals, u = np.linalg.eigh(np.asarray(k0 + h / 3, complex))
    for w, x in zip(vals, u.T, strict=True):
        assert abs(f.meter.read(x, x)[1, 2:4].sum() - w) < 1e-14
    for i, j in ((2, 3), (2, 4), (3, 4)):
        for phase in (1, 1j):
            assert abs(f.meter.read(u[:, i], phase * u[:, j])[1].sum()) < 1e-14
