"""Independent modal propagation and direct cap entropy differences."""

import json

import numpy as np
from scipy.linalg import helmert

from . import flux_pair as f
from .test_cap_mix import entropy

SAVED = json.loads(f.OUT.read_bytes())


def test_one_step_and_sensitivity():
    actual = f.read()
    for key in ("manifest_sha256", "cap_mix_sha256", "seams"):
        assert actual[key] == SAVED[key]
    _, g, _, _, _ = f.cm.chart_data()
    u = g["curl"][f.SEAMS].T
    # No single face or pair sharing an edge sees both displacements.
    for wire in g["curl"]:
        assert np.any(np.all(u[wire != 0] == 0, axis=0))
    z, _ = f.pulses(g)
    p = np.split(z, 2)[1]
    n = g["omega"]
    flux = np.sqrt(g["area"])[:, None] * g["axes"] * np.sqrt(n)
    np.testing.assert_allclose(flux @ p, u, atol=1e-13)
    free = (1 - g["eigenvalues"] / 18)[:, None] * p
    q = (n / 3)[:, None] * p
    np.testing.assert_allclose(
        (q.T @ (n[:, None] * q) + free.T @ (n[:, None] * free)) / 2,
        np.eye(2),
        atol=1e-13,
    )
    rec = "square_changes_40_33_then_7"
    for name, xyz in SAVED[rec].items():
        np.testing.assert_allclose(actual[rec][name], xyz, atol=1e-13)
        a, b, c = f.decode(xyz)
        cov = np.array([[a, c], [c, b]])
        expected = np.stack(((flux @ p)[40], (flux @ p)[33], (flux @ free)[7]))
        np.testing.assert_allclose(
            np.diag(expected @ cov @ expected.T), xyz, atol=1e-13
        )
    for row, new in zip(SAVED["caps"], actual["caps"], strict=True):
        assert row["faces"] == new["faces"]
        np.testing.assert_allclose(
            row["coefficients"], new["coefficients"], atol=1e-8, rtol=0
        )
        a, b, c = row["coefficients"]
        weights = np.array([a - c / 2, b - c / 2, 162 * c])
        assert min(weights) >= 0
        for label, squares in SAVED[rec].items():
            assert abs(weights @ squares - row["predicted"][label]) < 2e-10
        assert (abs(a) + abs(b) + 163 * abs(c)) * 1e-5 < 0.00015
        for key, slope in row["predicted"].items():
            assert abs(new["predicted"][key] - slope) < 1e-8
    assert len(set(SAVED["caps"][0]["predicted"].values())) == 1
    for row in SAVED["caps"][1:]:
        r = row["predicted"]
        assert r["same"] - r["opposite"] > 0.0603
        assert abs((r["same"] + r["opposite"]) / 2 - r["independent"]) < 2e-10
        assert r["held"] - row["coefficients"][0] - row["coefficients"][1] / 4 > 0.009


def test_direct_stationary_reference_entropy():
    # Independent amplitudes and Gaussian noise with the same second moments.
    _, g, _, _, _ = f.cm.chart_data()
    moments = {
        "same": (1, 1),
        "opposite": (1, -1),
        "independent": (1, 0),
        "held": (0.25, 0.3),
    }
    for row in SAVED["caps"]:
        ids = row["faces"]
        m = f.cm.cap(g, ids)
        v = m @ m.T / 2
        n = len(ids)
        d = np.zeros((2 * n - 1, 2))
        d[n - 1 : -1] = helmert(n) @ g["curl"][f.SEAMS][:, ids].T
        for tag, (b, c) in moments.items():
            t = d @ np.array([[1, c], [c, b]]) @ d.T
            for h in (2e-7, 1e-7):
                derivative = (
                    4 * entropy(v + h * t) - entropy(v + 2 * h * t) - 3 * entropy(v)
                ) / (2 * h)
                assert abs(derivative - row["predicted"][tag]) < 2e-5


def test_eight_face_free_history():
    # No eigensolver for propagation. Advance the raw two shears instead.
    _, g, _, _, _ = f.cm.chart_data()
    ids = SAVED["caps"][1]["faces"]
    c, a = g["curl"], g["area"][:, None]
    u = c[f.SEAMS].T
    boundary = abs(c[:, ids]).sum(1) == 1
    jumps = c[boundary] @ u
    np.testing.assert_array_equal(jumps.T @ jumps, np.diag([2, 6]))
    phi = u @ np.array([[1, 1], [1, -1]])
    potential = np.zeros_like(phi)
    v = f.cm.cap(g, ids)
    v = v @ v.T / 2
    history = np.array(SAVED["profile_eight_same_opposite"])
    np.testing.assert_allclose(
        f.read()["profile_eight_same_opposite"], history, atol=1e-8, rtol=0
    )
    assert np.all(history[1:, :, :2] < 1.85)
    assert np.all(history[1:, :, 2] < history[0, :, 2] - 0.06)
    assert np.all(history[1:, :, 3] > 0.0006)
    h = 1e-7
    for row in history:
        e = c @ potential
        turn = c.T @ e
        price = phi * (phi - turn / 3) / (2 * a) + abs(c.T) @ (e**2) / 4
        np.testing.assert_allclose(price[ids].sum(0), row[:, 0], atol=1e-9, rtol=0)
        centre = (phi - turn / 6)[ids]
        d = np.vstack(
            (
                helmert(8) @ potential[ids],
                helmert(8) @ centre,
                centre.sum(0) / np.sqrt(8),
            )
        )
        np.testing.assert_allclose(
            d[-1] ** 2 / (2 * v[-1, -1]), row[:, 3], atol=1e-9, rtol=0
        )
        for vec, slope in zip(d.T, row[:, 2], strict=True):
            increment = h * np.outer(vec, vec)
            direct = (
                4 * entropy(v + increment) - entropy(v + 2 * increment) - 3 * entropy(v)
            ) / (2 * h)
            assert abs(direct - slope) < 2e-5
        phi = phi - turn / 3
        potential = potential + phi / (3 * a)
