"""Verify both the equal-cost control and the signed-current inverse."""

import json
from math import sin
from unittest.mock import patch
import numpy as np
import pytest
from ..echo.test_echo import compare
from . import flip, runs


def test_recorded_pairs():
    # Check the inverse again with the independent electric instrument, without
    # using any contact word to calculate this second estimate of circulation.
    def audit(c, x, y):
        a, b = x[1], y[1]
        n = min(len(a["rate"]), len(b["rate"]))
        delta = a["rate"][:n] - b["rate"][:n]
        e = a["close"][:n] - b["close"][:n]
        kick = 0.08 * (2 * delta[:, :, 1] - 3 * delta[:, :, 3])
        expected = np.diff(e, axis=0, prepend=np.zeros((1, 30))) @ c + kick @ c.T @ c
        measured, _, _ = flip.invert(delta, c.T @ c)
        np.testing.assert_allclose(measured, expected[:-1], atol=1e-10, rtol=0)
        return recover(c, x, y)

    recover = flip.recover
    with patch.object(flip, "recover", audit):
        r = flip.report()
    compare(r, json.loads((runs.HERE / "flip.json").read_bytes()))
    assert max(r["held_errors"].values()) < 1e-10
    assert r["triples"] == 82
    assert sum(x["n"] > 0 for x in r["free"]) == 38
    assert r["free_detected"] == 66
    assert all(
        x["write"] > 36 and x["peak"] > 0.33 and x["error"] < 1e-10 for x in r["free"]
    )
    assert sum(row["writes"] for row in r["inverse"].values()) == 7057
    assert sum(row["nonzero"] for row in r["inverse"].values()) == 1194
    for row in r["inverse"].values():
        assert row["worst"] < 1e-10 and row["margin"] > 2e-6
    for row in r["flip"]:
        assert row["even"] * row["s"] == pytest.approx(0.000118980933506, abs=1e-11)
        assert row["cost"]["first_close"] == pytest.approx(0.5)
        assert row["cost"]["second_close"] < 0.4
        for result in row["changes"]:
            assert result["edge"] == (9 if result["q"] > 0 else 10)
            assert result["ring_jump"]["peak"] == pytest.approx(6 * sin(1 / 9))


def test_angular_coefficients():
    pair, c, w, _ = flip.calibration()
    np.testing.assert_array_equal(pair[25], [8, 17])
    np.testing.assert_array_equal(w @ c, 0)
    np.testing.assert_array_equal(np.flatnonzero(c[0]), [0, 1])
    np.testing.assert_array_equal(np.flatnonzero(c[25]), [6, 10])
    lap = c.T @ c
    np.testing.assert_array_equal((lap @ c[0])[:2], [6, 6])
    np.testing.assert_array_equal((lap @ c[25])[:2], [-1, 0])
    assert c[25] @ lap @ c[25] == 12
    assert w @ w == 6
    for s in (-1, 1):
        for q in (-1, 1):
            # Product-to-sum identity for the *even* expression only.
            v = s * (2 / 3 - 2 * flip.force(1 / 3))
            u = flip.force(2 / 3) / 3
            even = 0.96 * sum(sin(v / k) * sin(u / (2 * k)) ** 2 for k in (2, 3))
            assert even == pytest.approx(
                (flip.predict(s, q) + flip.predict(s, -q)) / 2, abs=1e-14
            )


def test_sign_and_bad_record():
    # First two real paired observations. Reversing the arm order preserves
    # both block magnitudes and must reverse the inferred signs.
    pair, c, _, _ = flip.calibration()
    names = ("flip-5-2-2", "cal-5-2-both-1")
    with np.load(runs.DATA, allow_pickle=False) as f:
        arms = [flip.packet.unpack(f, name) for name in names]
    a, b = [x[1]["rate"][:2] for x in arms]
    for s in (-1, 1):
        delta = s * (a - b)
        currents, _, _ = flip.invert(delta, c.T @ c)
        np.testing.assert_array_equal(currents[0], 2 * s * c[25])
    # Removing the doublet makes this damaged record inconsistent with the model.
    delta[:, :, 2:] = 0
    with pytest.raises(ValueError, match="unresolved"):
        flip.invert(delta, c.T @ c)
