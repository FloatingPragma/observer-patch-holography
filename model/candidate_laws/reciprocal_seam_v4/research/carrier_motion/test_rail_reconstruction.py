"""Exact frame and surface checks, including failing calibrations."""

import numpy as np
import pytest
import sympy as sy

from . import rail_reconstruction as m
from .rail_motion import read


def test_whole_holographic_chain():
    d = read("rail_reconstruction")
    assert d == m.make()
    chart = d["survey"]
    X = np.array(chart["positions"])
    R = np.asarray([[0, 0, -1], [1, 0, 0], [0, 1, 0]])
    Y = X @ R + np.array([2, -3, 5])
    for i in range(11):
        np.testing.assert_allclose((X - X[i]) @ R, Y - Y[i], atol=1e-12)
    for panel in d["panels"].values():
        assert panel["cross_error"] < 0.0000233
        assert panel["smallest_weight"] > 0.019
        assert panel["held_squared_range_miss"] < 0.00569


def test_missing_pivot_and_hidden_fourth_direction():
    a = read("rail_signals")
    G, _ = m.gram(a["panels"]["P"]["trits"], 1, a["edges"])
    assert G.rank() == 3
    # Entire J channel collapsed into A.
    H = G.copy()
    H[7, :] = H[1, :]
    H[:, 7] = H[:, 1]
    with pytest.raises(ValueError, match="independent"):
        m.spatial(H)
    # A hidden orthogonal component at K leaves the anchor block intact.
    G[8, 8] += sy.Rational(1, 100)
    assert G.rank() == 4
    with pytest.raises(ValueError, match="span"):
        m.spatial(G)


def test_held_sign_and_singular_response_are_detected():
    raw = read("rail_dials")
    row = raw["panels"]["outward"]["P"]
    D, Y = (m.sharp(row[k], raw["shots"]) for k in ("calibrated", "unknown"))
    changed = Y.copy()
    changed[0, 1] += sy.Rational(1, 1000)
    with pytest.raises(ValueError, match="witness"):
        m.certify(D, Y, (D, changed), sy.Rational(1, 20000))
    D[1, :] = D[2, :]
    with pytest.raises(ValueError, match="sharp"):
        m.certify(D, Y, (D, Y), 0)
