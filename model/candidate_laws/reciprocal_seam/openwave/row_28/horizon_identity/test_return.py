"""Independent reading and mutation checks from the saved detector records."""

import json
from fractions import Fraction as Q
from pathlib import Path

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_identity import (
    measure,
)

ROW = json.loads((Path(__file__).parent / "readings.json").read_bytes())


def test_outward_rim_sum_and_late_control():
    a, b, c = [[Q(x) for x in row] for row in ROW["initial_and_first_two_contrasts"]]
    assert sum(x * x for x in a) == 54
    y = [sum(x * z for x, z in zip(a, v, strict=True)) / 54 for v in (a, b, c)]
    signs = [a[i] for i in ROW["rim_indices"]]
    for read in ROW["rim_contrasts_3_through_6"]:
        y.append(sum(x * Q(z) for x, z in zip(signs, read, strict=True)) / 54)
    foil = list(map(Q, ROW["control_echo"]))
    assert y == list(map(Q, ROW["echo"]))
    assert y[:6] == foil[:6] and foil[6] - y[6] == Q(1, 39366)
    assert Q(2, 3000000) < foil[6] - y[6]
    # A false report in the first vector breaks the norm comparison.
    b[0] += Q(1, 100)
    with pytest.raises(ValueError, match="Visible span"):
        measure.decode(*map(sp.Matrix, (a, b, c, y)))


def test_back_predict_other_winding_without_shift_matrix():
    # Use the three-face one-step stencil directly as a control on the held outputs.
    faces = ROW["faces"]
    edges = [tuple(e) for e in ROW["links"]]
    C = sp.zeros(len(edges), len(faces))
    for j, rim in enumerate(faces):
        for u, v in zip(rim, rim[1:] + rim[:1], strict=True):
            C[edges.index(tuple(sorted((u, v)))), j] = 1 if u < v else -1
    current = 3 * C[:, 0]
    prior = current
    stencil = 2 * sp.eye(len(edges)) - C * C.T / 9
    for measured in ROW["opposite_held_contrasts"]:
        prior, current = current, stencil * current - prior
        assert current == sp.Matrix([sp.Rational(x) for x in measured])


def test_bearing_inversion_and_separation():
    arms = list(measure.geometry().values())
    m = [Q(a["squared_tangent_fraction"]) for a in arms]
    assert m == [Q(3, 7), Q(15, 31), Q(1, 2)]
    assert all(y - x > Q(1, 100) for x, y in zip(m, m[1:]))
    for a in arms:
        lo, hi = map(Q, a["inverse_at_plus_minus_0.005"])
        assert lo < Q(a["area_ratio"]) < hi
