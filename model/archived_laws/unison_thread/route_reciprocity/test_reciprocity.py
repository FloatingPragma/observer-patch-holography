"""Check the archived evidence and mathematical controls."""

import json
import numpy as np
import pytest

from ..ring_scale import pack
from . import read


def test_compact_response():
    actual = read.report()
    saved = json.loads((read.HERE / "response.json").read_bytes())
    assert actual["inputs"] == saved["inputs"]
    for section in ("checks", "first", "single", "two", "earlier"):
        assert set(actual[section]) == set(saved[section])
        for key, value in saved[section].items():
            np.testing.assert_allclose(actual[section][key], value, rtol=0, atol=1e-12)
    assert actual["earlier"]["margin"] > 4e-6
    assert actual["two"]["general_margin"] > 0.004
    assert 0.1397 < actual["first"]["gap"] < 0.1398
    assert actual["first"]["response_l2_lower"] > 0.044
    assert actual["first"]["gap_in_independent_errors"] < 0.022


def test_bad_contact_and_meter():
    mesh = pack.layout()
    data = pack.load()
    row = data["short"]
    row["close"][4, 0] += 1e-4
    with pytest.raises(ValueError, match="matched detector"):
        read.panel(mesh, data)
    row["words"][3, 397, 0] = 40 if row["words"][3, 397, 0] != 40 else 28
    with pytest.raises(AssertionError):
        read.gains(mesh, row)


def test_reciprocal_projection_with_hidden_modes():
    # Three detector ports and two hidden modes. Unequal gains,
    # source and detector adjoint in the weighted pairing.
    f = np.array([[1, -1, 0], [0, 1, 1], [0, 1, -1], [1, 1, 1]])
    j = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 0, -1], [0, -1, 1]])
    z = np.array([1, -2, 2, -1, 1])
    green = np.eye(5) - np.outer(z, z) / 16
    w = np.array([1, 2, 4])
    u = f @ j.T @ green @ j / w
    D = read.equations(f, u)
    assert np.max(abs(D @ np.ones(3))) > 0.1
    np.testing.assert_array_equal(D @ w, np.zeros(6))


def test_later_changes_include_new_drives():
    # Linear convolution with an intervening source. It passes only
    # after allowing the delayed response to that source.
    f = np.array([[1, 0, 1], [0, -1, 1], [0, 1, 1]])
    q = np.array([[1, -1, 0], [0, 0, 1], [1, 0, 1]])
    h = np.array([[1, 1, 0], [1, 0, 0], [0, 0, 1]]) / 2
    k = h @ h + h - np.eye(3)
    u = f @ h
    v = f @ k + q @ h
    assert np.max(abs(read.equations(f, v).sum(1))) > 0.1
    np.testing.assert_array_equal(read.delayed(f, u, q, v).sum(1), np.zeros(6))


def test_strict_certificate_without_optimization():
    # Independent scalar calculation in the frozen pair order.
    saved = json.loads((read.HERE / "response.json").read_bytes())
    records = pack.load()
    orig = records["original"]
    for e, c in zip(saved["two"]["edges"], saved["two"]["coefficient"], strict=True):
        parts = []
        for key in ("far", "short", "wait", "near"):
            x = records[key]
            f, q, r = [
                int(i) - int(j)
                for i, j in zip(orig["gain"][3:, e], x["gain"][3:, e], strict=True)
            ]
            u, v = orig["close"][4:, e] - x["close"][4:, e]
            parts.append((f, q, u - q, v - r))
        terms = []
        for i, (f, q, u, v) in enumerate(parts):
            for g, r, x, y in parts[i + 1 :]:
                terms.append((f * x - g * u, f * y - g * v - u * r + x * q))
        a = (0, 233, 0, 74, 138, 0)
        b = (-109, -94, 0, -246, 0, 105)
        z = sum(i * t + j * w for (i, j), t, w in zip(terms, a, b, strict=True))
        assert z / sum(abs(i) for i in a + b) == pytest.approx(c, abs=1e-12)
        assert c > 0.00438
