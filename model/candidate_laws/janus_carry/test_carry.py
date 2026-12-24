"""Check both the conditional finite argument and the actual settled experiments."""

from collections import Counter
from itertools import product
import json

import pytest

from . import cycle, law, reader, trial

DATA = json.loads(trial.RECORD.read_text(encoding="utf-8"))


@pytest.mark.parametrize("level", [0, 1])
def test_unprepared(level):
    assert trial.ordinary(level) == DATA[f"ordinary{level}"]


@pytest.mark.parametrize("level", [0, 1])
def test_probes(level):
    result = trial.probes(level)
    assert result == DATA[f"probes{level}"]
    score = result["scores"]
    assert (
        score["carry_errors"] == 0
        and min(score["fixed_errors"], score["immediate_errors"]) > 0
    )


def test_arrivals():
    result = trial.positions()
    assert result == DATA["positions"]
    assert result["scores"] == {
        "[0, 0, [7, 7, 7, 7], [7, 7, 7, 7]]": 40,
        "[0, 1, [2, 6, 7, 7], [2, 7, 6, 7]]": 40,
        "[1, 0, [2, 2, 2, 2], [2, 2, 2, 2]]": 40,
        "[1, 1, [2, 2, 2, 2], [2, 2, 2, 2]]": 40,
    }


def test_reciprocity():
    assert {m for m, _ in cycle.placements()} == {0} | {
        1 << h for h in range(80) if h % 4 != 3
    }
    result = cycle.audit()
    assert result == DATA["cycle"]
    assert result["cycles"] == 60 and result["missing"] == 0
    assert result["unmarked"] == [
        [False, True, False, True],
        [True, False, True, False],
    ]


@pytest.mark.parametrize("level", [0, 1])
def test_delivery(level):
    for options in ({}, dict(opening=1, launch=16)):
        books = [
            law.settle(level, 14567000 + level, order=i, **options) for i in range(3)
        ]
        assert books[0] == books[1] == books[2]
        trial.check(books[0], trial.neighbours(level))
    with pytest.raises(ValueError):
        law.settle(level, 1, launch=-1)


def test_orientation():
    signs = list(product((-1, 1), repeat=3))
    # Exercise the actual orientation rule using all eight pole reversals.
    for target in signs:
        words = Counter()
        verdicts = set()
        for sides in signs:
            settings = [
                (q, law.network.pole(i, x))
                for i, (q, x) in enumerate(zip((4, 5, 6), sides, strict=True))
            ]
            p = 0
            pairs = []
            for q, u in law.orient(p, settings, target):
                x, y = law.law.reports(p, q, u)
                p = law.network.pole(q, x * y)
                pairs.append((x, y))
            words[tuple(x for x, y in pairs)] += 1
            verdicts.add(tuple(x * y for x, y in pairs))
        assert len(verdicts) == 1
        assert words == {
            (a, b, c): 2
            for a, b, c in signs
            if a * b * c == target[0] * target[1] * target[2]
        }


def test_blind():
    # A small trivalent graph allows exhaustive inference over all openings.
    near = [[j for j in range(4) if j != h] for h in range(4)]
    cases = {}
    for launch, opening in product(range(16), repeat=2):
        history = (launch,) + reader.forecast(near, opening, launch, 5)
        cases.setdefault(history[:3], []).append(history[3:])
    for prefix, futures in cases.items():
        rank, answer = reader.blind(near, prefix, 3)
        assert 1 << (4 - rank) == len(futures)
        assert all(y[: len(answer)] == answer for y in futures)
        if len(answer) < 3:
            assert len({y[len(answer)] for y in futures}) > 1
    with pytest.raises(ValueError):
        reader.infer(near, [0, 1])


def test_recovery():
    near = trial.neighbours(0)
    # Any distant detector must have a unique two-contact path.
    sources = reader.senders(near)
    readings = {}
    for a in sources:
        endpoints = {c: 0 for b, c in reader.paths(near, a)}
        assert len(endpoints) == 6
        readings[a] = [endpoints, dict(endpoints)]
    assert reader.restore(near, readings) == 0
    with pytest.raises(ValueError, match="component"):
        reader.restore(near, {})
    # Flip a report on a redundant contact.
    counts = Counter(
        tuple(sorted((b, c))) for a in sources for b, c in reader.paths(near, a)
    )
    a, c = next(
        (a, c)
        for a in sources
        for b, c in reader.paths(near, a)
        if counts[tuple(sorted((b, c)))] > 1
    )
    readings[a][1][c] = 1
    with pytest.raises(ValueError, match="cycle"):
        reader.restore(near, readings)
