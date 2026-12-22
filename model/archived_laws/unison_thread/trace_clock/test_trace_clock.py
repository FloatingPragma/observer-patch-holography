"""Regression plus independent formulations of both measured contrasts."""

import json

import numpy as np
import pytest

from . import read


def test_delivery_counts():
    out = read.report()
    assert out["groups"] == 94
    assert out["instruments"] == out["fourth_detected"] == 564
    assert out["max_paired"] == 0
    assert out["max_rotation_fit"] < 1e-10
    assert out["max_third_modulus"] < 1e-10
    assert sum("bounds" in item for item in out["collisions"].values()) == 6
    assert out["case"]["projected"] == pytest.approx(0.072413236984, abs=1e-10)
    assert out["case"]["calibrated"]["free_gain"] < 2.68e-5
    assert max(item["opening_norm_change"] for item in out["panels"].values()) == 0
    saved = json.loads((read.HERE / "results.json").read_bytes())
    assert saved["manifests"] == out["manifests"]
    assert saved["plan"] == out["plan"]
    for label, item in out["collisions"].items():
        if "bounds" in item:
            assert abs(item["contrast"]) == pytest.approx(
                abs(saved["collisions"][label]["contrast"]), abs=1e-10
            )


def test_no_circle_from_delivered_corner():
    keys, x, *_ = read.pair.load()
    idx = [keys.index(f"reverse:1591006:1:{b}") for b in (0, 16, 24, 56)]
    raw = x["rate"].reshape(-1, 4, 6, 42, 4)[idx, 3, 3, 12, 2:]
    # Fit a centre by bisecting the first two chords. The fourth radius
    # fails even though all four data points come from this one sensor.
    square = np.sum(raw**2, axis=1)
    c = np.linalg.solve(2 * (raw[1:3] - raw[0]), square[1:3] - square[0])
    powers = np.sum((raw - c) ** 2, axis=1)
    np.testing.assert_allclose(powers[:3], powers[0], atol=1e-10)
    assert abs(powers[3] - powers[0]) > 0.1
    expected = json.loads((read.HERE / "results.json").read_bytes())["case"]["exact"]
    w = np.array(expected["weight"])
    np.testing.assert_allclose(w @ raw, 0.0, atol=1e-13)
    assert w @ powers == pytest.approx(expected["contrast"], abs=1e-10)
    assert read.circle(raw[:, 0] + 1j * raw[:, 1]) == pytest.approx(
        abs(expected["contrast"])
    )


def test_no_common_bisector():
    keys, x, *_ = read.pair.load()
    raw = x["rate"].reshape(-1, 4, 6, 42, 4)
    proof = json.loads((read.HERE / "results.json").read_bytes())["collisions"][
        "1591006:47:21:doublet"
    ]
    rows = []
    rhs = []
    for tag, indices in proof["rows"]:
        seed, q, home, arms, remote = tag.split(":")
        section = "all" if q == "-1" else "reverse"
        assert home == "47"
        i, j = [read.ARMS.index(a) for a in arms.split("-")]
        ids = [
            keys.index(f"{section}:{seed}:{q}:{8 * int(remote) + b}") for b in indices
        ]
        a, b = raw[ids, i, 2, 21, 2:]
        np.testing.assert_array_equal(a, b)
        a, b = raw[ids, j, 3, 21, 2:]
        rows.append(a - b)
        rhs.append(a @ a - b @ b)
    A = np.array(rows)
    z = np.linalg.svd(A, full_matrices=True)[0][:, -1]
    contrast = abs(z @ rhs) / sum(abs(z))
    assert contrast == pytest.approx(abs(proof["contrast"]), abs=1e-12)
    assert contrast > 0.008
    assert proof["bounds"]["free_gain"] < 0.011
