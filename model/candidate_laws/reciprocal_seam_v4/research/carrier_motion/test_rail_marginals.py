"""An independent reader of the four moments and the cubic ambiguity."""

import json
from itertools import combinations

import numpy as np
import pytest
import sympy as sy
from flint import nmod_mat

from . import rail_marginals as a

m = a.m


def test_replay():
    assert json.loads(json.dumps(a.make())) == m.read("rail_marginals")


def test_registered_moments():
    r = m.read("rail_marginals")
    Y = a.pilot(m.decode(m.read("rail_masked")["charge_code"]))
    for j, arm in enumerate(m.GROUPS):
        v = r["arms"][arm]
        sel = [8 * t + 4 * j + i for t in range(5) for i in range(4)]
        scale, M = a.design(Y[sel, :])
        assert list(map(str, scale)) == v["calibration_scale"]
        assert nmod_mat(m.rt.modular(M, 1013), 1013).rank() == 55
        ref = np.array(v["reference"])
        mixed = np.array(v["mixed"])
        b = a.deconvolve(ref, mixed, scale)
        np.testing.assert_allclose(b, v["normalized_moments"], atol=1e-14, rtol=0)
        p = a.recover(M, b)
        np.testing.assert_allclose(
            p,
            m.read("rail_masked")["release"]["common_distribution"],
            atol=1e-9,
            rtol=0,
        )
        # No matched reference correction in the control.
        ref[1:, :] = 0
        with pytest.raises(ValueError):
            a.recover(M, a.deconvolve(ref, mixed, scale))


def test_four_visits_and_three_moments():
    r = m.read("rail_marginals")
    Y = a.pilot(m.decode(m.read("rail_masked")["charge_code"]))
    weight = r["control"]["weights"]
    v = sy.Matrix([weight.get(m.labels(q), 0) for q in m.PAIRS])
    assert sum(v) == 0 and sum(map(abs, v)) == 84
    _, M = a.design(Y)
    assert M[:121, :] * v == sy.zeros(121, 1)
    assert M[121:, :] * v != sy.zeros(40, 1)
    for n in (0, 1):
        for take in combinations(range(5), 4):
            _, Z = a.design(Y[[8 * t + 4 * n + i for t in take for i in range(4)], :])
            assert nmod_mat(m.rt.modular(Z, 1013), 1013).rank() <= 53
        X = m.coordinates(("P", "Q")[n])
        mid = np.array([(X[i] + X[j]) / 2 for i, j in m.PAIRS])
        dx = np.array(v.T, dtype=float) @ mid / 42
        assert 0.04043 < np.linalg.norm(dx) < 0.04044
        assert (
            abs(float(sy.sympify(r["control"]["centre_gap_squared"])) - np.sum(dx * dx))
            < 1e-12
        )


def test_same_blank_distribution_can_hide_motion():
    # GB and GD are equally likely. Their shifts average to that for GC.
    Y = a.pilot(m.decode(m.read("rail_masked")["charge_code"]))
    b, c, d = (Y[:, m.PAIRS.index((0, j))] for j in (2, 3, 4))
    u = (b - d) / 4
    assert not u.is_zero_matrix
    # Each detector offset has the same fair +/- law in both runs.
    assert b - u == c + u and d + u == c - u
    for name in ("P", "Q"):
        X = m.coordinates(name)
        gap = np.linalg.norm((X[2] + X[4] - 2 * X[3]) / 4)
        assert 0.2628 < gap < 0.2629
