"""Controls independent of the boundary inversion."""

import json
from math import sqrt
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from . import volume_mass as m


def test_exact_boundary():
    result = m.network()
    assert result["outer_weights"] == ["16/29", "13/29"]
    assert result["trial"]["boundary"] == "8/95"
    assert result["trial"]["changed_flux"] == "21/475"
    # Compute the Dirichlet-to-Neumann operator from scratch.
    A = np.array(
        [
            [1, 0, -1, 0, 0, 0],
            [0, 1, 0, -1, 0, 0],
            [0, 0, 1, -1, 0, 0],
            [0, 0, 1, 0, -1, 0],
            [0, 0, 0, 1, 0, -1],
        ]
    )
    lap = A.T @ np.diag([1, 3, 1, 2, 1]) @ A
    o = [0, 1, 4, 5]
    b = lap[np.ix_(o, o)]
    c = lap[o, 2:4]
    influence = (b - c @ np.linalg.solve(lap[2:4, 2:4], c.T))[2:].sum(axis=0)
    assert_allclose(influence[2:], [16 / 19, 13 / 19])
    assert_allclose(influence @ [1.0, 1.0, 1.1, 1.0], 8 / 95)


def test_shared_geometry():
    for h in [-0.02, 0, 0.0002, 0.01, 0.04]:
        t = m.round_survey(h, 0.0001)
        expected = h / (2 * sqrt(1 - h))
        assert abs(t["mu"] - expected) < 1e-12
        assert abs(t["clock"] - sqrt((1 - h / 2) / (1 - h))) < 1e-12
        assert t["b_interval"][0] < t["b"] < t["b_interval"][1]
        assert t["mu_interval"][0] < expected < t["mu_interval"][1]
    # Test a non-spherical integration weight without using a metric fit.
    for b in (-0.04, 0, 0.03):

        def w(u):
            return 1 + u**3

        def relative(a, c):
            u = np.linspace(a, c, 10001)
            return np.trapezoid(w(u) * (1 + b * u) ** 1.5, u) / np.trapezoid(w(u), u)

        assert abs(m.invert(relative(0.75, 1) / relative(0, 0.25), w) - b) < 1e-10
        assert m.elasticity(0.75, b) > m.elasticity(0.25, b)


def test_deposited():
    a = m.read()
    fixed = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    for k in ("threshold_sha256", "panel_sha256", "network"):
        assert a[k] == fixed[k]
    for k in ("round", "blank"):
        for f in a[k]:
            assert_allclose(a[k][f], fixed[k][f], atol=1e-12)
    assert a["equal_ticks_F_J_upper"][1] < 1.000294
    assert a["equal_ticks_F_J_lower"][1] > 0.999706
    assert a["round"]["mu_interval"][0] > a["blank"]["mu_interval"][1]
