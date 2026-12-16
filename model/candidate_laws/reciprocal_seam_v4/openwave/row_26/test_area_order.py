"""Nested detector feasibility, positive realization and a single held failure."""

import json
from math import sqrt

import numpy as np
from scipy.linalg import eigh

from . import area_order as a


def test_one_new_pulse_passes_separately_but_fails_together():
    observed = a.modes.forms()
    for r in a.modes.RADII:
        eig = eigh(a.modes.entropy(observed, r), observed[0], eigvals_only=True)
        # Even 100 equal pairs suffice at each separate rim.
        assert a.modes.cost(eig, r**2, 44) < 2 * 0.99 * r**2 * (1 - r**2)
    k, arms = a.modes.launch_menu()
    b, m, e, h = a.modes.measure(k, arms[3] - 2 * arms[1] / 3)
    x, y = [
        (e - sqrt(1 - r * r) * (h + m / 4)) / (2 * r * b * 44) - r * r
        for r in (a.U, a.V)
    ]
    np.testing.assert_allclose([x, y], [0.29966215, 0.51466734], atol=1e-7)
    eps = 0.001
    assert (
        16 * (x - eps) ** 2 + 16 * (y - x - 2 * eps) ** 2 / 3 + 4 * (y - eps) ** 2 / 3
        > 2.01
    )


def test_positive_completion_three_rims():
    data = a.source()
    rims = a.modes.RADII
    pairs = 100
    budget = 2 * (1 - 1 / pairs)
    eta = a.certify(data, rims, pairs)["eta"]
    p, blocks = a.bins(data, rims, eta)
    # Use all 16 tensor coordinates for the symmetric double subspace.
    effects = []
    for mass, block in zip(p[:-1], blocks[:-1], strict=True):
        col = np.r_[mass, np.zeros(4), block.ravel() / sqrt(budget)]
        effects.append(np.outer(col, col) / mass)
    effects.append(np.eye(21) - sum(effects))
    for effect in effects:
        assert np.linalg.eigvalsh(effect)[0] >= -1e-11
    y = np.array([0.1, -0.2, 0.3, 0.4])
    e, j = data
    for r, effect in zip(rims, np.cumsum(effects[:-1], axis=0), strict=True):
        assert abs(effect[0, 0] - r**2) < 1e-14
        loss = (
            r**2 * (y @ y)
            - y @ effect[1:5, 1:5] @ y
            + sqrt(budget) * effect[0, 5:] @ np.kron(y, y)
        )
        target = y @ (e - sqrt(1 - r**2) * j) @ y / (2 * r * eta)
        assert abs(loss - target) < 1e-12


def test_continuum_integral_and_certificates():
    data = a.source()
    e, j = data
    assert np.linalg.eigvalsh(j - e)[0] > 0
    eta = 45.7283
    p, blocks = a.bins(data, (a.U, a.V), eta)
    expected = sum(np.outer(blocks[i], blocks[i]) / p[i] for i in [0, 2])
    nodes, weights = np.polynomial.legendre.leggauss(32)
    for x, w in zip(nodes, weights, strict=True):
        r = a.MID + x / 8
        d = (j / sqrt(1 - r**2) - e) / (4 * eta * r**3) - a.UNIT
        expected += w / 8 * 2 * r * np.outer(d, d)
    np.testing.assert_allclose(
        a.operator(data, None, eta), expected, atol=1e-11, rtol=0
    )
    saved = json.loads(a.OUT.read_text())["certificates"]
    for old, new in zip(saved, a.report()["certificates"], strict=True):
        assert old["rims"] == new["rims"]
        for key in new.keys() - {"rims"}:
            assert abs(new[key] - old[key]) < 1e-9
        assert new["minimum_density"] > 0.5 and new["minimum_eigenvalue"] > 0.1
    np.testing.assert_allclose(
        [row["eta"] for row in saved], [45.53579, 45.67212, 45.72829], rtol=0, atol=1e-5
    )
