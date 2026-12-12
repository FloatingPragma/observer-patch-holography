"""Check the receipt via loop equations, cut readings and the Python exchanges."""

from fractions import Fraction as F
from itertools import combinations
import json

import sympy as sp
from model.candidate_laws.reciprocal_seam.electric import swap_term, repair_terms
from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support import (
    measure as m,
)

DATA = json.loads(m.OUT.read_text())


def test_rebuild():
    assert DATA == m.run(DATA["source"], meter=DATA["meter"])
    c, h, left, back, right = DATA["charts"]
    assert [len(t["links"]) for t in DATA["charts"]] == [15, 19, 20, 19, 20]
    assert c["chosen"] == dict(
        pattern="5/36", blank="215/1008", cross="0", excess="5/36"
    )
    assert c["smallest_nonzero"] == "1/126"
    for t in (c, left, right):
        assert t["zero_cross"] == t["integral"] == [DATA["supports"]]
    assert len(back["zero_cross"]) == 2 and back["integral"] == [DATA["supports"]]
    assert h["zero_cross"] == h["integral"] == []
    assert h["chosen"] == dict(
        pattern="47/351", blank="79/378", cross="1/108", excess="67/468"
    )
    assert F(c["removed_by_five_bills"]) - F(h["removed_by_five_bills"]) == F(1, 1404)


def test_cuts_and_cycles():
    # Solve once using n-1 cuts and every loop, without owner potentials.
    homes = DATA["source"]["load_and_thirds"]
    for chart in DATA["charts"]:
        faces = chart["faces"]
        links = [(x, y) for x, y, _ in chart["links"]]
        sites = sorted(set(sum(faces, [])))
        cuts = [[int(i == x) - int(i == y) for x, y in links] for i in sites]
        loops = [set(m.walk(f)) for f in faces]
        signs = [[int(e in r) - int(e[::-1] in r) for e in links] for r in loops]
        inverse = sp.Matrix(cuts[:-1] + signs).inv()
        q = {i: homes[str(i)][1] if i in sum(faces[:3], []) else 0 for i in sites}

        def solve(charges):
            vector = [charges.get(i, 0) for i in sites]
            e = inverse * sp.Matrix(vector[:-1] + [0] * len(signs))
            assert sp.Matrix(cuts) * e == sp.Matrix(vector)
            return e

        total = solve(q)
        assert list(map(str, total)) == [f for x, y, f in chart["links"]]
        zeros = []
        for group in combinations([i for i in sites if q[i] == 1], 3):
            blank = solve({i: v for i, v in q.items() if i not in (m.A, *group)})
            if blank.dot(total - blank) == 0:
                zeros.append(list(group))
            if list(group) == DATA["supports"]:
                assert list(map(str, blank)) == chart["blank_links"]
                assert str(blank.dot(blank) / 36) == chart["chosen"]["blank"]
                assert str(blank.dot(total - blank) / 18) == chart["chosen"]["cross"]
                assert (
                    str((total.dot(total) - blank.dot(blank)) / 36)
                    == chart["chosen"]["excess"]
                )
        assert zeros == chart["zero_cross"]
        # Price the five-link displacement even if it has acquired curl.
        delta = {tuple(p[-1]) for p in m.PLANS}
        d = sp.Matrix([int(e[::-1] in delta) - int(e in delta) for e in links])
        assert d.dot(d) == 5
        assert sum(abs(x) for x in sp.Matrix(signs) * d) == int(
            chart["chosen"]["cross"] != "0"
        )
        assert str((2 * d.dot(total) - 5) / 36) == chart["removed_by_five_bills"]


def test_meter():
    for source, probe in zip((5, 6), DATA["meter"]["probe"], strict=True):
        expected = repair_terms(source, 0)
        assert [(r["left"], r["right"], r["changeThirds"]) for r in probe] == [
            (t.left, t.right, t.flux) for t in expected
        ]
        for chart, records in zip(
            DATA["charts"], DATA["meter"]["records"], strict=True
        ):
            volt = {(x, y): F(v) for x, y, v in chart["links"]}
            for path, row in zip(m.PLANS, records, strict=True):
                stocks = {m.A: source, m.B: 0, m.H: 4, m.X: 1, m.Y: 2, m.Z: 3}
                for (x, y), shift in zip(path, row["stage"] + [1], strict=True):
                    term = swap_term(stocks[x], stocks[y])
                    stocks[x], stocks[y] = term.left, term.right
                    assert shift == term.flux
                old = volt[x, y] if x < y else -volt[y, x]
                assert (old, old + shift) == (F(row["before"]), F(row["after"]))
                assert F(row["bill"]) == ((old + shift) ** 2 - old**2) / 36
