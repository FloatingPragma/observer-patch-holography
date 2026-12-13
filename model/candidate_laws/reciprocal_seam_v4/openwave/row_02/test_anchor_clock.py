"""Recovery, stationarity checks, endpoint blindness and held interference."""

from itertools import combinations
import json
from math import pi, remainder
from pathlib import Path

import numpy as np
import pytest

from ...dynamics import Sector
from ...runner import check
from . import anchor_clock as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_training_and_held():
    check(m.read(), DATA)
    for arm in DATA["arms"].values():
        assert arm["count"] == 2 and arm["edge"][0] == 0
        for line in arm["lines"]:
            assert line["error"] < 0.000696
            assert line["modulus"][0] < 1 < line["modulus"][1]
        for a, b in combinations(arm["lines"], 2):
            assert (
                abs(remainder(a["angle"] - b["angle"], 2 * pi))
                > a["error"] + b["error"] + 0.00596
            )
        assert arm["mixture"]["modulus"][1] < 0.708
        h = arm["held"]
        p = h["yes"] / m.N
        lo, hi = h["predicted"]
        assert lo < p - m.EPS < p + m.EPS < hi
        assert abs(p - h["marked"]) > 0.078
        assert abs(p - h["reversed_sign"]) > 0.156


def test_zero_current_reversal_and_common_phase():
    _, links = m.staggered.wiring(False)
    for _, sector, idx in m.paths(links):
        gates = m.layers(sector)
        sweep = np.linalg.multi_dot(gates[::-1])
        eig, start = np.linalg.eig(sweep)
        _, edge, d = m.contact(sector, idx)
        i = idx[0]
        v = start
        for gate in gates:
            v = gate @ v
            np.testing.assert_allclose(abs(v) ** 2, abs(start) ** 2, atol=1e-12, rtol=0)
        k, _, _ = m.contact(sector, idx)
        pre = start
        for g in gates[:k]:
            pre = g @ pre
        rows = m.observations(pre, sector, idx, edge)
        post = m.observations(gates[k] @ pre, sector, idx, edge)
        np.testing.assert_allclose(rows, post, atol=1e-12, rtol=0)
        reverse = start.conj()
        for g in reversed(gates[k + 1 :]):
            reverse = g @ reverse
        rr = m.observations(reverse, sector, idx, edge)
        np.testing.assert_allclose(rows, rr, atol=1e-12, rtol=0)
        for row, value in zip(rows, eig, strict=True):
            z = m.numerator(*row, d) / row[0]
            assert abs(z - value * np.exp(1j * len(gates) * sector.electric[i])) < 1e-10
            assert abs(z.conjugate() - m.numerator(*row, -d, -m.RATE) / row[0]) < 1e-12
        shifted = np.linalg.multi_dot([g * np.exp(-0.14j) for g in gates[::-1]])
        np.testing.assert_allclose(
            shifted, np.exp(-0.14j * len(gates)) * sweep, atol=1e-12
        )


def test_path_premise_and_contrast():
    # Reject an unresolved endpoint or a complete swap.
    with pytest.raises(ValueError):
        m.infer([0, 0, 0], 0)
    with pytest.raises(ValueError):
        m.numerator(0.5, 0.5, 0.5, 0, pi / 2)
    # Two stationary neutral inputs have identical positions and opposite exchange.
    s = Sector(((0, 1),), {0: 1, 1: 2}, (0,))
    modes = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    p = m.observations(modes, s, [0, 1], 0)
    np.testing.assert_allclose(p, [[0.5, 0.5, 0], [0.5, 0.5, 1]])
    for row, v, z in zip(p, modes.T, (1, -1j), strict=True):
        np.testing.assert_allclose(s.evolve(1, v), z * v, atol=1e-12)
        assert abs(m.numerator(*row, 0) / row[0] - z) < 1e-12


def test_three_leaf_tree_and_central_anchor():
    s = Sector(((0, 3), (0, 1), (0, 2)), {0: 5, 1: 0, 2: 0, 3: 0}, (0, 1, -3))
    gates = m.layers(s)
    eig, v = np.linalg.eig(np.linalg.multi_dot(gates[::-1]))
    assert abs(v).min() > 1e-5
    product = np.ones_like(v)
    for g, (edge,) in zip(gates, s.layers, strict=True):
        for i, j in enumerate(s.swaps[edge]):
            if i != j:
                d = (s.electric[j] - s.electric[i]) / 2
                rates = m.observations(v, s, [i, j], edge)
                product[i] *= np.array([m.numerator(*r, d) / r[0] for r in rates])
        v = g @ v
    for i, z in enumerate(product):
        np.testing.assert_allclose(
            z, eig * np.exp(3j * s.electric[i]), atol=1e-12, rtol=0
        )
