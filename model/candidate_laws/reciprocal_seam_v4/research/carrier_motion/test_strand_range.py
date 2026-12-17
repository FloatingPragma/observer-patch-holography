"""Distance-only checks of the two sets of held comparisons."""

import json

import numpy as np
import pytest

from . import strand_range as r


def test_replay():
    x = r.report()
    kept = json.loads((r.HERE / "strand_range.json").read_text())
    assert x["input_sha256"] == kept["input_sha256"]
    for home, row in x["charts"].items():
        assert row["choices"] == 2912
        assert row["max_held_error"] < 3.4e-10
        assert len(row["held"]) == 15
        assert row["squares"] == kept["charts"][home]["squares"]
        assert np.min(row["least_minors"]) > 0
        assert row["witness_grams"][2][0] > 0.208
        assert abs(row["without_echo_eigenvalues"][0]) < 1e-9
    assert x["comparison"]["max_bearing"] < 5e-10


def test_held_and_removed():
    z = json.loads((r.HERE / "strand_range.json").read_text())["charts"]
    assert not set(r.A) & set(r.E)
    for home, base in zip(["A", "E"], [r.A, r.E], strict=True):
        D = np.array(z[home]["squares"]) / r.DIGITS
        i, j = np.array(z[home]["held"]).T
        D[i, j] = D[j, i] = np.nan
        x = r.locate(D, base)
        assert np.isfinite(x).all()
        with pytest.raises(ValueError, match="rank"):
            r.differences(np.array(z[home]["without_internal_echoes"]))


def test_orthogonal_change():
    x = np.random.default_rng(1).normal(size=(10, 3))
    y = x[:, [1, 0, 2]] + np.array([2, 3, 4])
    q, b = r.change(x, y)
    assert np.linalg.det(q) < 0
    np.testing.assert_allclose(x @ q + b, y, atol=1e-12)
    np.testing.assert_allclose(r.REL @ x @ q, r.REL @ y, atol=1e-12)
