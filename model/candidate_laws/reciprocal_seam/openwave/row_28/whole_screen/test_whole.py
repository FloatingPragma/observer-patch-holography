from fractions import Fraction as Q
import json

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.whole_screen import read


def test_receipt():
    assert read.result() == json.loads((read.HERE / "record.json").read_text())


def test_gain_and_disjoint_flat_target():
    # Local aperture covers two cells of six. Neighbours are nonuniform.
    p = sp.Matrix([[2, 2, 0, 0, 0, 0], [0, 0, 1, 3, 0, 0], [0, 0, 0, 0, 5, 0]])
    m = p * (sp.eye(6) - sp.ones(6) / 6) * p.T
    assert read.fractions(m) == [Q(1, 3), Q(4, 15), Q(1, 6)]
    m[0, 1] *= 2
    with pytest.raises(ValueError):
        read.fractions(m)


def test_two_flat_targets_are_insufficient():
    # Different support fractions, same directed 2x2 readings after gains.
    def observed(a, b):
        v = sp.Matrix([a, b])
        return sp.diag(a, b) - v * v.T

    m = observed(sp.Rational(1, 4), sp.Rational(1, 4))
    n = observed(sp.Rational(1, 2), sp.Rational(1, 10))
    assert sp.diag(3, 5) * n * sp.diag(3, 5) == 12 * m


def test_extra_area_changes_full_compensation():
    c = read.loop.charts.sphere_chart(
        "observer 0", "registered", *read.loop.charts.archive(2)
    )
    for extra in [Q(1), Q(37), Q(10000)]:
        a, b = map(Q, read.twin(c, extra)["old_then_extended"])
        assert a > b > Q(1, 3)
