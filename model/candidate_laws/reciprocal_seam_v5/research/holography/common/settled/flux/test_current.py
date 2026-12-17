"""Independent checks of current, local splitting, pulse timing and detector contrasts."""

import json

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.flux import (
    current as f,
)
from scipy.linalg import expm


def receipt():
    return json.loads((f.HERE / "readings.json").read_text())


def test_replay():
    assert f.render() == (f.HERE / "readings.json").read_text()


def test_occupancy_versus_energy_continuity():
    q = f.held.quantum
    k = np.pi / 4
    D = (q.N - q.Z) / 2
    H = k * q.PULSE
    hD = (H @ D + D @ H) / 2
    assert np.allclose(1j * (H @ D - D @ H), k * q.Y)
    assert np.allclose(1j * (H @ hD - hD @ H), k**2 * q.Y)
    assert np.linalg.eigvalsh(hD)[0] < 0
    for n, coeff in enumerate([[0, 0], [1, 1], [0, 2], [-1, 1]]):
        u = expm(-1j * n * H)
        change = u.conj().T @ D @ u - D
        assert np.allclose(change, (coeff[0] * q.Y + coeff[1] * q.Z) / 2)
        assert np.allclose(k * change, u.conj().T @ hD @ u - hD)


def test_full_tangent_and_controls():
    data = receipt()
    assert data["determinant"] > 6e-11
    assert min(data["weights_N_initial_left_right"]) > 0
    p = data["p"]
    A = np.stack(
        [np.r_[m[0], np.array(f.actions(*m, p))[[0, 3, 4]]] for m in np.eye(4)]
    )
    assert np.allclose(
        A @ data["weights_N_initial_left_right"],
        data["coefficients_N_X_Y_Z"],
        rtol=0,
        atol=1e-11,
    )
    for key, axis in data["axes"].items():
        v = np.array(axis["direction"])
        assert np.min(1 / 8 - abs(v) / 10) > 0
        assert max(abs(sum(v[i:j])) for i, j in [(0, 4), (4, 6), (6, 8)]) < 1e-11
        assert abs(v @ data["guard"]) < 1e-11
        shifts = np.array(data["free_per_attempt"]) @ v / data["acceptance"]
        y, z = axis["Y_Z_slope"]
        x = axis["X_slope"]
        assert np.allclose(shifts[:6], f.actions(0, x, y, z, p), rtol=0, atol=1e-11)
        assert np.isclose(
            axis["entropy_slope"], np.dot([x, y, z], data["coefficients_N_X_Y_Z"][1:])
        )
        if key == "held_Y":
            assert abs(shifts[3] + shifts[4]) < 1e-11
            assert max(abs(np.array(data["marked_per_attempt"])[:6] @ v)) < 1e-11
            assert abs(shifts[6]) > 0.23 and abs(sum(shifts[6:])) < 1e-11
        if key == "held_Z":
            assert y == 0 and axis["entropy_slope"] > 0.00084
        if key == "fixed_transfer":
            assert z == -y and axis["entropy_slope"] < -0.002
        if key == "fixed_final":
            assert max(abs(shifts[1:6])) < 1e-10 and shifts[0] > 0.23


def test_remote_holdout():
    old = json.loads(f.BASE.read_text())
    data = receipt()
    shots = data["new_C_samples"]
    p = data["p"]
    k = ((1 - p) / 2 + p * p) / 2
    target = -k * old["certificate"]["per_attempt_D_contrast"]
    assert abs(target - data["axes"]["held_Y"]["C_contrast_per_attempt"]) < 1e-12
    observed = np.subtract(*shots["hits_minus_plus"][::-1]) / shots["trials_each"]
    assert abs(observed - target) < shots["uncertainty"]
    assert observed + shots["uncertainty"] < 0
    assert (
        abs(observed + k * old["observed"])
        < shots["uncertainty"] + shots["forecast_uncertainty"]
    )
