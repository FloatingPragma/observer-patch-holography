from collections import Counter
from itertools import product
import json
from pathlib import Path

from . import finite, race, retime, traffic, trial
from ..echo import blind
from ... import law


def test_all_four_sign_starts():
    for w in product((-1, 1), repeat=4):
        safe = all(all((row*2)[i:i+4] != w for i in range(1, 6))
                   for row in (w+x for x in product((-1, 1), repeat=2)))
        assert safe == race.qualifies(w)
    assert sum(map(race.qualifies, product((-1, 1), repeat=4))) == 6


def test_all_meetings_and_all_reference_words():
    near = law.network.levels()[1][0].across.tolist()
    edges = trial.links(near)
    ring = next(row for row in blind.cycles(edges) if 2 in row)
    assert ring == [2, 11, 7, 29, 33, 25]
    for pair in [(3, 5), (0, 1)]:
        for path in traffic.continuations(edges, (pair,)):
            changed = 0 if pair == (3, 5) else 2+int(11 in path[1])
            turns = "".join("-" if (0 in row) ^ (trial.quiet(t) < 0) else "+"
                            for t, row in enumerate(finite.turns(near, path), 1))
            assert turns == race.EXPECTED[changed]
            if changed == 3:
                assert 2 in path[6] and 25 in path[5]
            else:
                assert all(set(ring).isdisjoint(row) for row in path)
    for tags in product((-1, 1), repeat=6):
        expected = ("tags", "tags", "turns")
        for group, result in enumerate(expected):
            turns = [1 if c == "+" else -1 for c in race.EXPECTED[group]]
            assert race.race(zip(turns, tags*2)) == (
                result if race.qualifies(tags[:4]) else "unqualified")


def test_missing_steps():
    assert retime.counts(0) == {(1, 1): 24}
    counts = retime.counts(2)
    for index, expected in enumerate(({4: 4, 5: 18, 7: 2}, {2: 2, 3: 2, 5: 20})):
        hist = Counter()
        for row, n in counts.items():
            hist[row[index]] += n
        assert hist == expected


def test_released_races():
    data = json.loads(Path(__file__).with_name("race.json").read_text())
    assert data["angular"] == list(race.EXPECTED)
    assert data["matched"] == [[0, 4, 3, 97], [0, 6, 12, 74], [8, 4, 6, 89], [8, 6, 12, 62]]
    sums = Counter()
    for group, a, b, n in data["joint"]:
        expected = ("tags", "tags", "turns", "gap")[group]
        assert {a, b} <= {"unqualified", expected}
        sums[group] += n
    assert sums == {0: 512, 1: 512, 2: 246, 3: 266}
