"""Algebraic controls only, plus decisions on the three archived deliveries."""

from hashlib import sha256
import json

import numpy as np
from scipy.stats import norm

from . import focus, read

HERE = read.HERE


def test_intervals():
    assert read.interval(1, 0, -1) == [[None, -1], [1, None]]
    assert read.interval(-1, 0, 1) == [[-1, 1]]
    assert read.interval(1, -2, 1) == [[1, 1]]
    assert read.interval(2, 0, 1) == []
    assert read.interval(0, 0, 0) == [[None, None]]
    assert read.interval(2, -2, 0) == [[1, None]]


def test_window_and_forced_motion():
    rng = np.random.default_rng(340)
    a = rng.normal(size=(73, 6))
    U, _ = np.linalg.qr(rng.normal(size=(6, 3)))
    m = np.array([5, 5, 6, 6, 6, 6])
    q = read.trailing(a, U, m)
    for j in (31, 43, 72):
        direct = U.T @ np.diag(a[j - 31 : j + 1].mean(0) / m) @ U
        np.testing.assert_allclose(q[j], direct, atol=1e-14)
    a[44:] += 100
    np.testing.assert_array_equal(q[:44], read.trailing(a, U, m)[:44])
    x, h = rng.normal(size=(2, 7, 3))
    inputs = rng.normal(size=(7, 16, 3))
    K = read.force_kernel(q[34:41], np.arange(1, 4))
    initial = np.column_stack((x, h))
    for step in range(16):
        x = x + h + inputs[:, step]
        h = h - np.einsum("bij,bj->bi", K, x)
    actual, F = read.propagate(initial, inputs, K)
    np.testing.assert_allclose(actual, np.column_stack((x, h)), atol=1e-10)
    shift = rng.normal(size=initial.shape)
    alt, _ = read.propagate(initial + shift, inputs, K)
    np.testing.assert_allclose(alt - actual, read.apply(F, shift), atol=1e-10)


def test_joint_detector_control():
    # Synthetic exact forced wave, reversing restoration is detectable.
    n = 150
    J = np.sin(np.arange(n) * 0.3)[:, None] * 20
    H = np.zeros_like(J)
    Y = np.zeros_like(J)
    for t in range(n - 1):
        Y[t + 1] = Y[t] + J[t] + H[t]
        H[t + 1] = H[t] - 0.25 * Y[t + 1]
    q = np.full((n, 1, 1), 0.375)
    p = read.panel(Y, H, J, np.roll(Y, -1, axis=0), q, np.ones(1), np.eye(1), 1)
    assert p["balance"]["tail"] > 0.99
    assert p["models"]["full"]["tail"] > 0.99
    for k in ("reverse", "zero", "omit"):
        assert p["models"][k]["tail"] < read.ALPHA
    assert p["models"]["reverse"]["z"] > read.Z


def test_angular_decisions():
    result = json.loads((HERE / "result.json").read_bytes())
    assert result["alpha"] == read.ALPHA == 0.01 / 138
    assert result["plan"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    for key, n, directory in (
        ("long", 4388, "level3"),
        ("short", 514, "level3_repeat"),
    ):
        path = HERE.parent / "circulation" / directory / "manifest.json"
        assert result[key + "_digest"] == sha256(path.read_bytes()).hexdigest()
        assert [r["rank"] for r in result[key]] == list(read.RANKS)
        for row in result[key]:
            for p in row["panels"]:
                h = p["h"]
                assert p["starts"] == list(range(32, n - h + 1, h + 1))
                assert p["balance"]["tail"] > read.ALPHA
                models = p["models"]
                assert set(models) == {"full", "zero", "reverse", "omit", "scalar"}
                full = models["full"]
                assert full["df"] == len(p["starts"]) * 2 * row["rank"]
                reject = full["tail"] < read.ALPHA or abs(full["z"]) > read.Z
                assert reject == (
                    (h == 16 or row["rank"] >= 8)
                    if key == "long"
                    else (h == 16 and row["rank"] == 15)
                )
                assert (abs(full["z"]) > read.Z) == (
                    key == "long" and h == 16 and row["rank"] >= 8
                )


def test_focus_at_wider_cutoff():
    data = json.loads((HERE / "focus.json").read_bytes())
    original = json.loads((HERE / "result.json").read_bytes())
    held = json.loads((HERE / "held.json").read_bytes())
    assert data["plan"] == sha256((HERE / "FOCUS_PLAN.md").read_bytes()).hexdigest()
    assert data["cutoff"] == focus.Z
    ranks = {p["rank"] for p in held["reading"]["panels"]} - {"all"}
    assert len(ranks) == 8
    wide = norm.isf(0.01 / (2 * 3 * (5 + len(ranks))))
    for key, floor in (("long", 31298), ("short", 11296), ("held", 30757)):
        assert data[key + "_digest"] == (
            held["manifest"] if key == "held" else original[key + "_digest"]
        )
        rows = data[key]
        assert rows["quiet"]["edges"] == rows["memory"]["edges"]
        assert rows["quiet"]["edges"] < rows["all"]["edges"]
        for k, row in rows.items():
            z = abs(row["contrast"]) / row["se"]
            assert z > wide > focus.Z
            np.testing.assert_allclose(row["focus"], 2 * (z - focus.Z) ** 2)
            if k == "quiet":
                assert int(2 * (z - wide) ** 2) == floor
