"""Independent readback from the sharp material and field operations."""

from fractions import Fraction as F
import json

import sympy as sp
from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS,
    ElectricField,
    repair_terms,
    swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.branches import (
    openings as o,
)

CHART = json.loads(o.support.OUT.read_text())["charts"][0]
FLUX = {(a, b): F(v) for a, b, v in CHART["links"]}
DATA = json.loads(o.OUT.read_text())


def prepared(vacant):
    # Use all three colours instead of the common representative.
    prefix = 1553752000
    word = {x: 0 for x in DATA["sites"]}
    for j, site in enumerate((644, 666, 691, 996, 998, 1016)):
        word[prefix + site] = 1 + j % 3
    word[o.A], word[prefix + 999] = 6, 5
    word[o.B if vacant == o.H else o.H] = 4
    return word


def test_guard_and_swap():
    assert o.run() == DATA
    word = prepared(o.H)
    field = ElectricField(FLUX, FLUX, faces=CHART["faces"])
    # A whole endpoint exchange via A, with propagation parked during preparation.
    for a, b in ((o.H, o.A), (o.A, o.B), (o.H, o.A)):
        t = swap_term(word[a], word[b], field.read(a, b))
        field.apply_term(a, b, t)
        word[a], word[b] = t.left, t.right
    assert word == prepared(o.B)
    assert all(field.read(a, b) == v for (a, b), v in FLUX.items())
    for vacant in (o.H, o.B):
        word = prepared(vacant)
        assert field.divergence() == {i: CHARGE_THIRDS[v] for i, v in word.items()}
        for a, b in FLUX:
            for i, j in ((a, b), (b, a)):
                terms = repair_terms(word[i], word[j])
                if {i, j} == {o.A, vacant}:
                    assert len(terms) == 4
                    assert sum(t.amplitude**2 for t in terms if t.flux) == F(1, 2)
                else:
                    (t,) = terms
                    assert (t.left, t.right, t.flux) == (word[i], word[j], 0)


def test_cut_solution_and_first_response():
    # Ground one potential and solve for each stationary work directly from the cuts.
    sites = DATA["sites"][:-1]
    D = sp.Matrix([[int(i == a) - int(i == b) for a, b in FLUX] for i in sites])
    inverse = (D * D.T).inv()
    initial = F(DATA["initial_work"])
    assert initial == sum(v * v for v in FLUX.values()) / 36 == F(355, 1008)
    for arm in DATA["arms"]:
        peer = arm["vacant"]
        for term in repair_terms(6, 0, FLUX[o.A, peer]):
            field = ElectricField(FLUX, FLUX, faces=CHART["faces"])
            field.apply_term(o.A, peer, term)
            after = field.divergence()
            q = sp.Matrix([after[i] for i in sites])
            stationary = F((q.T * inverse * q)[0]) / 36
            full = sum(field.read(*e) ** 2 for e in FLUX) / 36
            moved = term.flux != term.prior_flux
            record = arm["outcomes"][int(moved)]
            assert full - initial == F(record["field_change"])
            assert stationary - initial == F(record["stationary_change"])
            assert full - stationary == F(record["radiation"]) == F(int(moved), 14)
            field.step()
            assert field.divergence() == after
            assert list(map(str, field._magnetic.values())) == record["first_magnetic"]
    assert [a["outcomes"][1]["field_change"] for a in DATA["arms"]] == ["-1/84", "3/28"]
