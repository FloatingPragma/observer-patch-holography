"""Test the integer witness, native bounds and controls without calling a solver."""

import json
from fractions import Fraction as F
from itertools import combinations

import pytest

from . import three_groups as g


def test_all_openings_and_margins():
    answer = g.check(json.loads(g.FILE.read_text()))
    assert answer["three_groups"] > F(17, 10**8)
    assert answer["three_pairs"] > F(59, 10000)
    assert answer["apart"] > F(16, 10000)
    assert answer["three_touch"] > F(35, 1000)
    assert len(g.PLACES) == 210
    # Cross-check by placing the spare and enumerating every weak seat.
    possible = set()
    for weak in combinations(range(10), 4):
        for s in weak:
            order = [int(k in weak) for k in range(10) if k != s]
            if s % 3 == 0 and all(sum(order[i : i + 3]) == 1 for i in (0, 3, 6)):
                possible.add(tuple(i for i in range(10) if i not in weak))
    assert len(possible) == 81
    assert possible == {x for x in g.PLACES if g.patterns(x)["three_groups"]}


def test_constraints():
    cap, balance = g.constraints()
    assert len(cap) == 1272 and len(balance) == 433
    for j in range(5 * g.SIZE):
        assert sum(row.get(j, 0) for row in balance) == (j < g.SIZE) - (j >= 4 * g.SIZE)
    for row in cap:
        assert (
            sum(v == 2 for v in row.values())
            == sum(v == -5 for v in row.values())
            == sum(v == -7 for v in row.values())
        )
    for k in range(37):
        assert F(24, 49) < g.outward.transfer(k) < F(25, 49)
    # Without exchange the very same opening can violate the cap.
    placement = (0, 1, 2, 3, 4, 5)
    assert not g.patterns(placement)["three_groups"]
    j = g.PLACES.index(placement)
    assert any(sum(row.get(t * g.SIZE + j, 0) for t in range(5)) > 0 for row in cap)


def test_bad_witness():
    data = json.loads(g.FILE.read_text())
    weights = data["weights"]["apart"]
    assert g.certify("apart", [0] * len(weights)) == 0
    weights[0] = -1
    with pytest.raises(ValueError):
        g.check(data)
    data["homes"].reverse()
    with pytest.raises(ValueError):
        g.check(data)
