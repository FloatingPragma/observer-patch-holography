from fractions import Fraction
from itertools import product
import json
from math import comb, exp
from pathlib import Path

import pytest

from . import directions, reader
from .. import law, panels
from ..motion.chart import links


def test_single_shot_upper_bound():
    left, bound = Fraction(1, 480), Fraction(0)
    for k in range(10, -1, -1):
        mass = Fraction(comb(10, k)*3**(10-k), 4**10)
        keep = min(left, mass)
        bound += keep*Fraction(3)**(2*k-10)
        left -= keep
    assert left == 0 and bound == Fraction("0.660662841796875")
    assert 2400*exp(5e-11)*(29/32)**128 < 0.0081


def test_effect_of_both_masks():
    # Keep one occupied mask fixed or leave all three masks fresh.
    for slot, tag in product((-1, 0, 1, 2), (-1, 1)):
        votes = []
        for a in product((-1, 1), repeat=3):
            if slot >= 0 and a[slot] != tag:
                continue
            b = [(-1 if k == slot else 1)*a[(k-1) % 3]*a[(k+1) % 3] for k in range(3)]
            votes.append(1 if sum(b) > 0 else -1)
        assert 2*sum(votes) == (1 if slot >= 0 else -1)*len(votes)


def test_fresh_direction_extractor():
    near = law.network.levels()[1][0].across.tolist()
    for i, (rule, tag) in enumerate((("alternating", -1), ("alternating", 1), ("routed", -1))):
        seed, marks = next(directions.launches(i, tag))
        books = law.turn.record(1, law.settle(1, seed, rule, negatives=marks))["books"]
        before = list(directions.angular(near, books))
        # Simultaneously reverse x and y, preserving q, w and the page envelope.
        # This is a detector control, not a second settlement.
        def reverse(word):
            return [word[0], *(v ^ 3 for v in word[1:])]

        for book in books:
            for r in range(2, 12):
                book[r] = [reverse(book[r][0]), list(map(reverse, book[r][1])), []]
        assert list(directions.angular(near, books)) == before


def test_path_reader():
    near = law.network.levels()[1][0].across.tolist()
    groups = panels.groups(80)
    edges = links(near)
    tables = reader.candidates(edges, groups)
    data = json.loads(Path(__file__).with_name("directions.json").read_text())
    for i, row in enumerate(data):
        assert len(set(s for s, _ in directions.launches(i, row["tag"]))) == 256
        assert row["count"] == 256
        hypothesis = row["tag"] if row["rule"] == "alternating" else 0
        path = reader.path(edges, 0, hypothesis)
        assert row["addresses"] == [x for x, in path]
        assert row["positive"] == [[x//3] for x, in path[:10]]
        assert row["matches"] == [True, True] and all(row["located"])
        assert row["weakest"][0] > 0 and row["errors"] == 0 and row["reversed_errors"] == 800
        sums = [[1 if h in site else -1 for h in range(80)] for site in row["positive"]]
        # Entries 2–7 suffice. The four later direction scores only check the result.
        answers, _ = directions.interpret(tables, groups, sums[:6])
        assert all(x["suffix"] == {path[6:]} for x in answers)
        assert directions.interpret(tables, groups, sums)[0] == answers
        sums[0][0] = 0
        with pytest.raises(ValueError):
            directions.interpret(tables, groups, sums)
