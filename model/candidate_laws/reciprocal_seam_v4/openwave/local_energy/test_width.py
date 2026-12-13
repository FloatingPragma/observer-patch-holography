"""Independent counts from dual forests and a three-stop seam check."""

from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from ...runner import check
from . import width
from .reach import matrices

DATA = json.loads(Path(width.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(width.read(), DATA)


def test_dual_forests():
    c, _, _ = width.chart_data()
    base = [c.index[e] for e in width.BASE]
    ends = [
        tuple(j for j, face in enumerate(c.curl) if i in face)
        for i in range(len(c.seams))
    ]

    def independent(seq):
        groups = {}
        for i in (*base, *seq):
            if not ends[i]:
                return False
            a, b = ends[i]
            while a in groups:
                a = groups[a]
            while b in groups:
                b = groups[b]
            if a == b:
                return False
            groups[a] = b
        return True

    others = [i for i in range(len(ends)) if i not in base]
    for row in DATA["counts"]:
        assert (
            sum(independent(s) for s in combinations(others, row["extra"]))
            == row["independent"]
        )


def test_three_stops():
    c, _, k, _ = matrices()

    def observed(extra):
        ids = [c.index[tuple(e)] for e in [*width.BASE, *extra]]
        initial = sp.eye(k.rows)[:, ids]
        # Electric discrepancy of a sharp write from its reference.
        previous = sp.zeros(k.rows, len(ids))
        current = k * initial
        bank = []
        for _ in range(3):
            bank.append(current[ids, :])
            previous, current = current, 2 * current - k * current - previous
        a, b, d = bank
        return a.row_join(2 * a - b).col_join((2 * a - b).row_join(d + 5 * a - 4 * b))

    for witness in DATA["losses"]:
        gram = observed(witness["extra"])
        assert gram[:5, :5].rank() == 5 and gram.rank() == 9
        relation = sp.Matrix([sp.Rational(x) for x in witness["relation"]])
        assert gram * relation == sp.zeros(10, 1)
        assert observed([*witness["extra"][:2], (6, 20)]).rank() == 10
