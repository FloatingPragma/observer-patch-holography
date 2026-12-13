"""Check the sharp labels, the neutral edge bound and the registered field step."""

from fractions import Fraction as F
import json
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS as Q,
    ElectricField,
    repair_terms,
    swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.star import (
    measure as m,
)

R = json.loads(m.OUT.read_text())
S = R["archive"]


def test_single_and_double():
    assert m.measure(S) == R
    assert R["run"] == "level202-r7904"
    assert all(
        {t.left, t.right} == {4, 5}
        for x, y in [(0, 6), (6, 0)]
        for t in repair_terms(x, y)
    )
    # x points toward the neutral partner. b is its relative charge.
    x = sp.Symbol("x")
    bounds = []
    for b in {0 - q for q in Q}:
        norm = x**2 + (3 + x) ** 2 / 2 + (x + b) ** 2 / 2
        bounds.append(norm.subs(x, sp.solve(sp.diff(norm, x), x)[0]) / 36)
    assert min(bounds) == sp.Rational(3, 32) > sp.Rational(1, 12)
    quiet = [S["rows"][str(i)] for i in [1553752816, 1553752852]]
    assert [r[1:] for r in quiet] == [[1, 1, -3, -3, 0, 0, 0], [2, 2, -3, -3, 0, 0, 0]]
    assert Q[5] == Q[6] == -3
    assert len(repair_terms(5, 0)) == 1 and len(repair_terms(6, 0)) == 4


def test_native_booking_and_stationary_readout():
    edges = [(x, y) for x, y, *_ in R["links"]]
    fields = []
    for j in range(2, 5):
        f = ElectricField(
            edges,
            {edge: F(row[j]) for edge, row in zip(edges, R["links"])},
            faces=S["faces"],
        )
        f.step()
        assert [f.read(*edge) for edge in edges] == [F(row[j]) for row in R["links"]]
        fields.append(f)
    blank, before, after = fields
    incident = S["stars"][str(m.A)]
    assert [after.read(m.A, j) - blank.read(m.A, j) for j in incident] == [-1] * 3
    assert before.divergence() == {x: S["rows"][str(x)][4] for x in before.divergence()}
    term = swap_term(4, 1, before.read(m.H, m.B))
    before.apply_term(m.H, m.B, term)
    assert before.divergence() == after.divergence()
    assert sum((before.read(*e) - after.read(*e)) ** 2 for e in edges) / 36 == F(1, 210)
    before.step()
    assert [str(before._magnetic[tuple(f)]) for f in S["faces"]] == ["0", "1/3"]
    assert (
        F(R["after"]) - F(R["blank"])
        == F(1, 12)
        == F(R["immediate_excess"]) - F(1, 210)
    )
