"""Recount by occupied set and solve the contact cuts and loops directly."""

from fractions import Fraction as F
from itertools import combinations
import json
from math import lcm

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support import (
    discharge as d,
)

RECORD = json.loads(d.RESULT.read_text())
CHARTS = json.loads(d.OUT.read_text())["charts"]


def test_receipt_and_bounds():
    assert d.measure() == RECORD
    assert RECORD["terms"] == 104
    p = RECORD["panels"]
    assert [
        p[k]["at_or_below_blank"]
        for k in ("any", "source", "partner", "both", "group_and_partner")
    ] == [24, 0, 5, 0, 0]
    assert RECORD["expanded"]["both"]["at_or_below_blank"] == 2
    high, low = F(p["both"]["minimum"]), F(p["partner"]["minimum"])
    assert high == F(85, 336) and low == F(29, 144)
    assert high - F(RECORD["residual_limit"]) == F(5, 126)
    assert F(RECORD["mean_clear_fraction_upper"]) == F(3, 13)
    assert (3 * high + 10 * low) / 13 == F(RECORD["residual_limit"])


def incidence(chart):
    ids = sorted(set(sum(chart["faces"], [])))
    edges = [(x, y) for x, y, f in chart["links"]]
    cuts = sp.Matrix([[int(i == x) - int(i == y) for x, y in edges] for i in ids])
    cycles = [set(zip(f, f[1:] + f[:1], strict=True)) for f in chart["faces"]]
    loops = sp.Matrix(
        [[int(e in c) - int(e[::-1] in c) for e in edges] for c in cycles]
    )
    return ids, cuts, loops


def test_projected_cut():
    ids, cuts, _ = incidence(CHARTS[0])
    a = cuts[ids.index(d.A), :]
    assert a.dot(a) == 3
    for x, y in combinations([i for i, t in enumerate(ids) if t != d.A], 2):
        v = cuts[x, :] + cuts[y, :]
        u = v - v.dot(a) * a / 3
        assert u.dot(a) == 0 and u.dot(u) <= F(14, 3)
    assert F(3, 14) - F(RECORD["residual_limit"]) == F(1, 1008)


def recount(chart, panels):
    ids, cuts, loops = incidence(chart)
    lift = cuts[:-1, :].col_join(loops).inv()[:, : len(ids) - 1]
    scale = lcm(*(int(x.q) for x in lift))
    exact = np.array(lift.T * scale, dtype=np.int64)
    assert np.array_equal(sp.Matrix(exact.tolist()), lift.T * scale)
    assert exact.shape[1] * (12 * int(np.abs(exact).max())) ** 2 < 2**63
    # First choose all eight nonzero readings. Only then assign the signs.
    for row in panels:
        available = [i for i, x in enumerate(ids) if x not in row["zero_cuts"]]
        occupied = np.array(list(combinations(available, 8)))
        q = np.zeros((len(occupied), len(ids)), dtype=np.int64)
        np.put_along_axis(q, occupied, 1, axis=1)
        count = passed = 0
        best = None
        bound = F(chart["chosen"]["blank"]) * 36 * scale**2
        for pair in combinations(range(8), 2):
            sample = q.copy()
            np.put_along_axis(sample, occupied[:, pair], -3, axis=1)
            field = sample[:, :-1] @ exact
            square = (field**2).sum(axis=1)
            minimum = F(int(square.min()), 36 * scale**2)
            best = minimum if best is None else min(minimum, best)
            passing = square <= bound.numerator // bound.denominator
            if row["zero_cuts"] == [d.H]:
                assert np.all(sample[passing, ids.index(d.A)] == 1)
            count += len(square)
            passed += int(passing.sum())
        assert (count, passed, str(best)) == (
            row["assignments"],
            row["at_or_below_blank"],
            row["minimum"],
        )
        w = row["witness"]
        values = sp.Matrix(
            [int(i in w["positive"]) - 3 * int(i in w["negative"]) for i in ids]
        )
        e = lift * values[:-1, :]
        assert cuts * e == values and e.dot(e) / 36 == best


def test_independent_count():
    recount(CHARTS[0], RECORD["panels"].values())
    recount(CHARTS[1], [RECORD["expanded"]["both"]])
