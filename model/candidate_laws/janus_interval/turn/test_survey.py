"""Audit the two chart readers and their independent signal forecasts."""

from itertools import combinations, product
import json
from math import isqrt
from random import Random

import pytest

from . import chart, survey


def risk(n, steps, repeats):
    """Integer upper bound in millionths for any false pairing in six surveys."""
    unit = 10**8
    root = isqrt(5*unit**2)
    # Upward bounds on (14+cos(2 pi k/5))/15, in units of 1/(60*unit).
    bound = [60*unit, 55*unit+root+1, 55*unit-root, 55*unit-root, 55*unit+root+1]
    total = 0
    for first, second in product((0, 1), repeat=2):
        law = {(0, 0): 5**(first+second)}
        for _ in range(steps):
            new = {}
            for (a, b), weight in law.items():
                for x, y, z in product((0, 1), repeat=3):
                    i, j = (a+x-z) % 5, (b+y-z) % 5
                    value = weight*5**(x+y+z)*bound[first*i]*bound[second*j]
                    new[i, j] = new.get((i, j), 0)+value
            law = new
        total += sum(law.values())
    denominator = 36*(216*(60*unit)**2)**steps
    ratio = (total*unit+denominator-1)//denominator
    return (3*n*(n-2)*ratio**repeats*10**6+unit**repeats-1)//unit**repeats


def test_false_pairs():
    assert risk(20, 5, 52) < 4700
    assert risk(80, 11, 24) < 700


def test_triple_filter():
    # Compare the packed eliminations with a direct scalar simulation of each proposal.
    rng = Random(749)
    panel = [[[(rng.randrange(6), rng.randrange(-6, 5), rng.randrange(2))
               for _ in range(11)] for _ in range(9)] for _ in range(2)]

    def possible(i, peers):
        for rows in panel:
            moves = 0
            memory = {}
            for t, (q, excluded, x) in enumerate(rows[i]):
                for j in peers:
                    r, _, y = rows[j][t]
                    different = x != y
                    old, count = memory.get(j, (different, 0))
                    moves += (q != r) and (different != (count >= 2))
                    memory[j] = different, 0 if different == old else count+1
                if moves % 5 == excluded:
                    return False
        return True

    for i in range(9):
        choices = combinations((k for k in range(9) if i != k), 3)
        assert list(chart.triples(panel, i)) == [p for p in choices if possible(i, p)]


@pytest.mark.parametrize("level", [0, 1])
def test_survey(level):
    result = survey.collect(level)
    assert result == json.loads(survey.RECORD.read_text(encoding="utf-8"))[level]
    n = (20, 80)[level]
    assert result["pair_sizes"] == [n//2]*6
    assert result["multiplicity"] == [[2, 3*n//2]]
    assert result["alternatives"] == [[1, n]]
    assert result["faces_and_euler"] == [12, (0, 30)[level], 2]
    assert result["agree"] and result["correct"]
    stats = result["held"]
    assert stats["words"] == n*n
    assert sum(stats[f"front_{k}"] for k in range(3)) == n*(n-1)
    assert stats["front_0"] == stats["absent"] + stats.get("later", 0)
