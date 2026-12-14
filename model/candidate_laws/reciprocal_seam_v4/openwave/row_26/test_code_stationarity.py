"""Independent checks of four derivatives, their resolution and a joint area control."""

from fractions import Fraction as F
import json

import numpy as np
from sympy import Matrix

from . import code_stationarity as cs
from . import phase_capacity as pc


def test_record_table():
    d = json.loads(cs.OUT.read_text())
    assert cs.read() == d
    r = np.array(d["returns"]) / cs.UNIT
    slopes = np.array(d["entropy_differentials"]) / cs.UNIT
    c = np.array(d["coefficients"]) / cs.UNIT
    assert np.max(abs((r[1:] - r[0]) @ c - slopes)) < 1e-8
    assert d["stress_reading"] is d["area_calibration"] is None
    assert d["proper_volume_derivatives"] is None
    # If time labels are scrambled and only their average retained, all
    # the columns of the observed contrast table become proportional.
    marks = np.tile(r[:, 1:].mean(axis=1)[:, None], (1, 9))
    assert np.linalg.matrix_rank((marks[1:] - marks[0]) @ c[1:]) == 1


def test_entropy_from_fresh_copies():
    d = json.loads(cs.OUT.read_text())
    states, gates = cs.src.inputs()
    ref = states["reference"]
    eps = 0.00001
    for probe, row in zip(cs.probes(gates), d["entropy_differentials"], strict=True):
        assert np.linalg.eigvalsh(probe).min() > -1e-12
        assert abs(np.trace(probe) - 1) < 1e-12
        f = gates[1] @ gates[0]
        assert np.linalg.norm(f @ probe @ f.conj().T - probe) < 1e-12

        def measured(t):
            return np.array(
                [pc.entropy(q) for q in cs.regions(ref + t * (probe - ref))]
            )

        difference = (measured(eps) - measured(-eps)) / (2 * eps)
        assert np.max(abs(difference - np.array(row) / cs.UNIT)) < 1e-7


def test_finite_margin():
    d = json.loads(cs.OUT.read_text())
    inv = (Matrix(d["entropy_differentials"]) / cs.UNIT).inv()
    assert sum(q * q for q in inv) < 240**2
    # σ_min of the three normalized comparisons above .54 for both gains >= .5
    assert (1 - F(".54") ** 2) ** 2 > F(1, 2)
    assert (F(1, 240) - 4 * F(".000072")) * F(".54") > F(".00209")


def test_common_area_response():
    # Pair columns [H5,H3] then [H4,H2]. A differential can have either sign.
    for k in (1, 2, 16):
        row = Matrix([[1, -k, 0, 0]])
        for C in (Matrix.eye(2), Matrix([[k, 2 * k], [1, 2]])):
            S = (Matrix.eye(2) - C).row_join(C)
            assert S.rank() == 2
            tested = S.col_join(row)
            assert (tested.rank() == 2) == (Matrix([[1, -k]]) * C == Matrix.zeros(1, 2))
