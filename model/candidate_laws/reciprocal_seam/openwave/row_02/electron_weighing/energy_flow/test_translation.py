"""Independent coercivity, reciprocity, path spectrum and winding control checks."""

from fractions import Fraction as Q
from hashlib import sha256
import json

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.energy_flow import translation
from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.energy_flow import field_turns
from model.candidate_laws.reciprocal_seam.electric import ElectricField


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


def test_field_surveys_recover_winding_after_unequal_free_appointments():
    words = json.loads(translation.WORDS.read_bytes())
    edges, faces, curl = field_turns.chart(words)
    assert curl*curl.T == sp.Matrix([[6, -1, 0], [-1, 6, -1], [0, -1, 6]])
    gains = field_turns.turn_calibrations(words, curl)
    assert {ratio for ratio, _, _ in gains} == {sp.Rational(19, 3)}
    assert [gain for _, _, gain in gains] == [Q(4,3), Q(7,6), 1] * 2
    replay = []
    for j, calibration in enumerate(gains):
        base = list(map(Q, words["balanced"]["words"][j]["field"]))
        wound = list(map(Q, words["wound"]["words"][j]["field"]))
        shift = [q-p for p, q in zip(base, wound, strict=True)]
        for k, elapsed in ((-3, 4), (-1, 3), (0, 0), (1, 2), (2, -3)):
            e = [p+k*d for p, d in zip(base, shift, strict=True)]
            field = ElectricField(edges, dict(zip(edges, e, strict=True)), faces=faces)
            for _ in range(abs(elapsed)):
                field.step(inverse=elapsed < 0)
            before = sp.Matrix([field.read(*edge) for edge in edges])
            field.step()
            after = sp.Matrix([field.read(*edge) for edge in edges])
            assert field_turns.read_turn(curl, calibration, before, after) == k
            magnetic = sp.Matrix([field._magnetic[face] for face in faces])
            replay.append([j, k, elapsed, list(map(str, after)), list(map(str, magnetic))])
            assert field_turns.invariants(curl, after, magnetic) == field_turns.invariants(
                curl, sp.Matrix(e), sp.zeros(3, 1)
            )
    # At the last address the negative turn hides completely on the first invariant.
    e = sp.Matrix(base)
    zero = sp.zeros(3, 1)
    before = field_turns.invariants(curl, e, zero)
    after = field_turns.invariants(curl, e - sp.Matrix(shift), zero)
    assert (after[0]-before[0], after[1]-before[1]) == (0, -1)
    # Exact complete outputs from the pinned Collider field reader on the same
    # 30 bookings, in the registered edge and face order.
    raw = json.dumps(replay, separators=(",", ":")).encode()
    assert sha256(raw).hexdigest() == "b059b925f656415552bc8d2a3057cfb3a4b2200e9a8b8f74cc2ba42d5d38c960"
