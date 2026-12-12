"""Check the journal, the exact equal-slope witnesses and the colour reader."""

from fractions import Fraction as Q
import json
from math import log

import numpy as np
import pytest

from . import read as r


def test_signed_windows():
    data = r.record()
    assert data == json.loads((r.HERE / "record.json").read_bytes())
    assert data["new_remote"] == 91149109
    for window in data["windows"]:
        left = list(map(Q, window["coefficients"]))
        assert sum(left) == 1
        for col in zip(*window["counts"], strict=True):
            assert sum(a * b for a, b in zip(left, col, strict=True)) == 0
        assert Q(window["minimum_relative_error"]) * sum(map(abs, left)) == 1
    assert data["windows"][0]["determinant"] == -8
    assert data["windows"][1]["determinant"] == -3260782495426110


def test_nonnegative_readers():
    data = r.record()
    for trial in data["bounds"]:
        a, b = [
            data["selected"][str(trial[key])]["inlet_load"] for key in ("first", "last")
        ]
        t = Q(trial["minimum_ratio"])
        e = Q(trial["minimum_relative_error"])
        assert t * (1 - e) == 1 + e
        assert min(Q(y) - t * x for x, y in zip(a, b, strict=True)) == 0
        assert any(x and t * x == y for x, y in zip(a, b, strict=True))


def test_order_and_commits():
    cases = r.record()
    direct = cases["code_first_three"]
    inverted = r.pulse([[1] * 3, [2, 1, 2, 1, 2], [1, 0, 1, 2, 1, 1]])
    assert direct == inverted
    previous = 1
    for step, bits in zip(direct, (3, 11, 19), strict=True):
        assert step["three_equal"]["gap"] == pytest.approx(bits * log(2), abs=1e-10)
        assert step["rejected"] == pytest.approx(
            2 / 3 * (previous - 2**-bits), abs=1e-10
        )
        previous = 2**-bits
    for name, cost in [("single", 1), ("double", 2)]:
        rows = cases["per_commit_controls"][name]
        rates = [row["three_equal"]["gap"] for row in rows]
        np.testing.assert_allclose(
            np.diff([0, *rates]), cost * log(2), atol=1e-10, rtol=0
        )


def test_different_shapes_same_determinant():
    # Noncommuting, off-balance intermediate visits. The final pair is balanced.
    a = np.diag([0.5, 1.0])
    b = np.array([[0.75, 0.25], [0.25, 0.75]])
    assert np.linalg.norm(a @ b - b @ a) > 0.1
    factors = [a, b, 0.5 * np.linalg.inv(b), 0.5 * np.linalg.inv(a)]
    out = np.eye(2)
    for f in factors:
        assert np.linalg.svd(f, compute_uv=False)[0] <= 1 + 1e-14
        out = out @ f
    np.testing.assert_allclose(out @ out.T, np.eye(2) / 16, atol=1e-14, rtol=0)
    assert -sum(log(abs(np.linalg.det(f))) for f in factors) == pytest.approx(log(16))
