"""Checks of the withheld mixed responses and independent transit control."""

import json

import numpy as np

from . import depth_check as d


def receipt():
    return json.loads(d.SOURCE.with_name("depth_check.json").read_bytes())


def test_ruler_family():
    rng = np.random.default_rng(7123)
    u, v, w = rng.normal(size=(3, 2))
    locations = np.array([0 * u, u, u + v, 2 * u + v, w])
    points = locations[np.array(d.motion.born.SITES)]
    heights = rng.normal(size=10)
    C = points.mean(1)
    base = np.square(C[:, None] - C).sum(-1)
    shifts = rng.normal(size=(2, 10))
    for t in [0, 1, 3.5]:
        m = (
            base
            + t * (heights[:, None] - heights) ** 2
            + shifts[0, :, None]
            + shifts[1, None, :]
        )
        z = np.array(
            [[-0.5 * a @ m @ b for b in d.CHECKS] for a in (d.FIRST, d.SECOND)]
        )
        assert abs(np.linalg.det(z)) < 1e-12
        if t == 0:
            assert np.max(abs(z)) < 1e-12
        else:
            assert np.max(abs(z)) > 0.1


def test_trits():
    out = d.native()
    assert receipt()["native"] == out
    for station in out["predictions"]:
        assert station["held_cosine_lower"] > 0.6118
        for t in station["checks"]:
            assert t["relative_mse_ceiling"] < 0.349 and t["relative_mse"] < 1.7e-6


def test_support_count():
    onset = d.first_support()
    assert receipt()["independent_onset"] == onset
    s, W, labels, birth = d.motion.apparatus()
    pos = np.array(d.motion.JOINT)[labels, 0]
    trial = np.zeros((120, 10), complex)
    for j, pair in enumerate(d.motion.born.SITES):
        if pair == (1, 2):
            trial[:, j] = birth
            continue
        mask = np.all(W[:, list(pair)] == [4, 5], axis=1)
        other = sorted(set(range(5)) - set(pair))
        idx = np.flatnonzero(mask & np.all(W[:, other] == [2, 3, 1], axis=1)).item()
        trial[idx, j] = 1
    U = d.motion.unitary(s)
    target = np.array(onset["returns"])
    for n in range(1, 4):
        trial = U @ trial
        p = (abs(trial) ** 2).T @ np.eye(10)[pos]
        assert np.min(p[target == n]) > 0.00823
        assert np.max(p[target > n], initial=0) < 1e-24
    # Nonlinear symmetric conversion still gives a negative determinant.
    table = (target**2 + target.T**2) ** 2
    c = np.array(
        [[-0.5 * u @ table @ v for v in d.CHECKS] for u in (d.FIRST, d.SECOND)]
    )
    assert np.linalg.det(c) < 0


def test_radio():
    rec = receipt()
    assert rec["archive"] == d.radio.SHA
    expected = {"climb": 0, "straight": 0, "circle": 6, "disperse": 4}
    for name, values in rec["radio"].items():
        assert len(values) == 12
        assert sum(t["unit_improves"] for t in values) == expected[name]
        assert all(t["guaranteed"] == (name != "straight") for t in values)
        assert all(t["flipped_relative_mse"] > 1 for t in values)
        if name != "straight":
            assert min(t["held_cosine_interval"][0] for t in values) > 0.198
        if name == "straight":
            assert max(t["uncertain_gain"][1] for t in values) < 0


def test_held_gain_survives_hidden_edit():
    rng = np.random.default_rng(81)
    data = rng.integers(200, 1300, size=(4, 30, 8, 7))
    x = d.comparisons(data)
    data[:, 1::2, :, :] = data[:, 1::2, ::-1, :]
    y = d.comparisons(data)
    assert [a["gain"] for a in x] == [a["gain"] for a in y]
    assert [a["relative_mse"] for a in x] != [a["relative_mse"] for a in y]
