"""Independent coercivity, reciprocity, path spectrum and winding control checks."""

from fractions import Fraction as Q
import json

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.energy_flow import translation


def test_six_residues_and_exact_coercivity():
    words = json.loads(translation.WORDS.read_bytes())
    coefficients = translation.winding_potentials(words)
    for j, (constant, linear, quadratic) in enumerate(coefficients):
        assert (constant, linear, quadratic) == (Q(55, 72), Q(j-2, 2), Q(3, 2))
        # Complete the square in V - 3 k²/4 - 1/72 for every real k.
        assert constant - Q(1, 72) - linear**2 / (4 * (quadratic - Q(3, 4))) >= 0
    constant, linear, quadratic = coefficients[5]
    assert constant - linear + quadratic == Q(3, 4) + Q(1, 72)
    # A shift across the former wall changes V even at k = 0.
    assert sum(coefficients[0]) - coefficients[5][0] == Q(1, 2)


def test_erasing_the_field_winding_breaks_the_native_closing_step():
    words = json.loads(translation.WORDS.read_bytes())
    words["wound"]["words"][0]["field"] = words["balanced"]["words"][0]["field"]
    with pytest.raises(AssertionError):
        translation.winding_potentials(words)


def test_open_and_periodic_directions():
    opened, periodic, momentum = translation.finite_controls()
    assert all(mult == 1 for mult in opened.eigenvals().values())
    assert sorted(periodic.eigenvals().values()) == [1, 1, 2, 2]
    assert momentum.eigenvals() == {0: 2, sp.sqrt(3)/2: 2, -sp.sqrt(3)/2: 2}


def test_fundamental_gap_and_detector_reflection():
    words = json.loads(translation.WORDS.read_bytes())
    coefficients = translation.winding_potentials(words)
    levels, gap = translation.trap_gap(coefficients)
    assert levels[0][1] < levels[1][0]
    assert gap == (Q("0.1667782141"), Q("0.1667782143"))
    # n -> 4-n exchanges the two half-lines about site 2. Verify each residue
    # symbolically, including j=5 for which the quotient changes by another turn.
    k = sp.Symbol("k", integer=True)
    for j, (a, b, c) in enumerate(coefficients):
        dk, mirror = divmod(4-j, 6)
        d, e, f = coefficients[mirror]
        assert sp.expand(d + e*(dk-k) + f*(dk-k)**2 - (a + b*k + c*k*k)) == 0
    assert words["path"][1] == 1557806192
    # One incident seam together with this address selects k=0 uniquely.
    seam = sorted((words["path"][1], words["path"][2]))
    at = words["edges"].index(seam)
    f0 = Q(words["balanced"]["words"][1]["field"][at])
    f1 = Q(words["wound"]["words"][1]["field"][at])
    assert (f0, f1) == (Q(3, 2), Q(-3, 2))
