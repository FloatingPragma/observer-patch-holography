"""Check the sealed summaries and the detector mathematics. Full replay in audit_sign."""

from hashlib import sha256
import json

import numpy as np
from scipy.special import roots_hermitenorm

from . import mixed, neighbor, sign
from .test_joint import MANIFEST, HERE


def report(name):
    row = json.loads((HERE / f"{name}.json").read_bytes())
    plan = HERE / f"{name.upper()}_PLAN.md"
    assert sha256(plan.read_bytes()).hexdigest() == row["plan"]
    assert row["manifest"] == MANIFEST
    return row


def test_opposite_parity():
    rng = np.random.default_rng(1234)
    k = rng.normal(size=(36, 100))
    for parity in (5, 6):
        t = np.arange(parity, len(k) - 5, 2)
        alt = k.copy()
        alt[parity % 2 :: 2] *= -1
        for radius in (1, 5):
            rank = neighbor.order(k, t, radius)
            np.testing.assert_array_equal(rank, neighbor.order(alt, t, radius))
            other = neighbor.order(-k, t, radius)
            np.testing.assert_array_equal(rank, other[:, ::-1])


def test_gaussian_response():
    z, weights = roots_hermitenorm(48)
    weights /= weights.sum()
    u = np.linspace(-0.998, 1.002, 301)
    x = u[:, None] + np.sqrt(neighbor.VAR) * z
    for w, a, b in sign.TRIALS:
        raw = sign.observed(x, w, a)
        assert (1 - b * raw > 0).all()
        expected = np.sin(w * u) * (1 - np.cos(w * (u - a)))
        np.testing.assert_allclose(raw @ weights, expected, atol=1e-13)
        assert expected.min() >= -2
        assert np.min(expected[u >= 0]) >= 0


def test_control_only():
    # Mathematical sensitivity controls, never passed to the archive reader.
    rng = np.random.default_rng(35)
    noise = rng.normal(size=(256, 642)) * np.sqrt(97 / 300)
    # Every label has one sign, alternating. The global histogram cannot
    # distinguish this from having both signs on every label.
    single = np.where(np.arange(len(noise)) % 2 == 0, -0.5, 0.8)[:, None]
    two = np.where(np.arange(noise.shape[1]) % 2 == 0, -0.5, 0.8)[None, :]
    assert mixed.compare(noise + single)["labels"] == 0
    assert mixed.compare(noise + two)["labels"] > 100


def test_scores():
    moments = report("neighbor")["results"]
    assert len(moments) == 48
    assert all(item["negative"]["count"] == 0 for item in moments)
    rows = report("sign")["results"]
    assert len(rows) == 49 and rows[0]["negative"] == 4713
    checks = []
    for row in rows:
        tests = row["tests"]
        assert len(tests) == 12
        for r in tests:
            excess = r["log"] - np.log(588 / 0.01)
            assert excess <= r["count"] * np.log1p(2 * r["b"])
            assert r["count"] == 0 or excess > (r["count"] - 1) * np.log1p(2 * r["b"])
        assert row["negative"] == max(r["count"] for r in tests)
        if row["tail"] == "low" and (row["width"], row["radius"], row["shift"]) == (
            16,
            1,
            0,
        ):
            checks.append((row["start"], row["labels_lower"]))
    assert sorted(checks) == [(6, 29), (7, 34)]
    assert report("both")["reading"]["certified"] == 3323
    assert all(row["labels"] == 0 for row in report("power")["results"])
    result = report("mixed")["reading"]
    assert result["negative"] + result["positive"] + result["ceiling"] == 4388
    assert result["labels"] == max(0, np.ceil(result["score"] - np.log(588e6)))
    assert result["trimmed_labels"] == 457
    assert result["first_retained"] <= mixed.THRESHOLD < result["last_excluded"]


def test_drop_largest():
    rng = np.random.default_rng(151)
    k = np.where(np.arange(642) % 2, -0.5, 0.8) + rng.normal(size=(150, 642)) * np.sqrt(
        97 / 300
    )
    row = mixed.compare(k)
    x = k + 0.002
    g = np.exp(97 / 600) * np.sin(x) - 0.5 * (
        np.exp(97 / 150) * np.sin(2 * x - 0.6) + np.sin(0.6)
    )
    raw = np.minimum(
        np.log(1 - 0.025 * g).sum(axis=1),
        (k.sum(axis=1) - 1) / np.sqrt(642 * 97 / 300) - 0.5,
    )
    assert row["trimmed_labels"] >= row["labels"] > 0
    left = len(k) - row["trimmed_labels"]
    ordered = sorted(raw)
    assert sum(ordered[:left]) <= mixed.THRESHOLD < sum(ordered[: left + 1])
