"""Recovery for all code inputs, boundary entropy and a withheld phase check."""

from itertools import product
import json
from math import log, sqrt

import numpy as np
import sympy as sp

from . import sector_area as s


def test_complementary_recovery():
    # Exact intertwining for matrix units of M and both generators of M'.
    # The two nonzero amplitudes in the flag-one block must be equal.
    v = sp.Matrix(s.encoding()).applyfunc(lambda x: 0 if not x else 1)
    v = v * sp.diag(1, 1, 1 / sp.sqrt(2), 1 / sp.sqrt(2))
    np.testing.assert_allclose(
        np.array(v, dtype=float), s.encoding(), atol=1e-15, rtol=0
    )
    assert v.T * v == sp.eye(4)
    kron = sp.kronecker_product
    for flag in range(2):
        p = sp.eye(2)[:, flag] * sp.eye(2)[flag, :]
        assert kron(sp.eye(8), p, sp.eye(2)) * v == v * kron(p, sp.eye(2))
        for i, j in product(range(2), repeat=2):
            unit = sp.eye(2)[:, i] * sp.eye(2)[j, :]
            assert kron(p, unit, sp.eye(8)) * v == v * kron(p, unit)


def test_hidden_flag_phase_and_entangled_edge():
    # The coherent and dephased flags give the same two sets of local readings.
    field = np.array([[1, -1j], [1j, 1]]) / 2
    coherent = np.kron(np.ones((2, 2)) / 2, field)
    erased = np.kron(np.eye(2) / 2, field)
    a, b = s.margins(coherent)
    a0, b0 = s.margins(erased)
    np.testing.assert_allclose(a, a0, atol=1e-15)
    np.testing.assert_allclose(b, b0, atol=1e-15)
    rho = a.reshape(2, 2, 2, 2, 2, 2).trace(axis1=2, axis2=5).reshape(4, 4)
    np.testing.assert_allclose(rho, erased, atol=1e-15)
    # A joint flag flip reads the overlap of the two distinct edge states.
    x = np.array([[0, 1], [1, 0]])
    v = s.encoding()
    flags = np.kron(np.kron(x, np.eye(4)), np.kron(x, np.eye(2)))
    edges = np.kron(np.kron(np.eye(4), x), np.kron(np.eye(2), x))
    for observable, target, target0 in [(flags, 1 / sqrt(2), 0), (edges, 0.5, 0.5)]:
        effect = v.T @ observable @ v
        assert abs(np.trace(effect @ coherent) - target) < 1e-14
        assert abs(np.trace(effect @ erased) - target0) < 1e-14


def test_entropies_and_held_readings():
    def binary(p):
        return -p * log(p) - (1 - p) * log(1 - p)

    assert s.report() == json.loads(s.OUT.read_text())
    for control in s.report()["controls"]:
        c = control["c"]
        for row in control["readings"]:
            t = row["t"]
            p = 0.5 - c * t
            assert row["field_one_A"] == 0.25 + t
            assert row["flag_one_B"] == p
            assert row["edge_one_A"] == row["edge_one_B"] == p / 2
            outside = binary(p) + p * log(2)
            assert abs(row["entropy_B"] - outside) < 1e-12
            assert abs(row["entropy_A"] - outside - binary(0.25 + t)) < 1e-12
        h = 1e-5
        sa, sb = [
            (s.entropy(x) - s.entropy(y)) / (2 * h)
            for x, y in zip(
                s.margins(s.launch(c, h)), s.margins(s.launch(c, -h)), strict=True
            )
        ]
        assert abs(sa - control["entropy_A_slope"]) < 2e-9
        assert abs(sb - control["edge_entropy_slope"]) < 2e-9
