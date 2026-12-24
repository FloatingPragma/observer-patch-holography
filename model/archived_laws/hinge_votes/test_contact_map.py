"""Audit disjoint early wave readings and recovery with a missing page."""

import json
from itertools import product
from pathlib import Path

import pytest

from . import contact_map as cm, journal, map_trial, rim


def test_order():
    # Build the second-reception catalogue directly with the journal.
    keys = {b: set() for b in (8, 9)}
    for v, signs in product(rim.LAUNCH, rim.SIGNS):
        words = tuple(
            signs[k] * (v[3 + k] if i == (k + 2) % 3 else v[i])
            for i in range(3)
            for k in range(3)
        )
        sent, _ = journal.send(
            words, tuple(x * journal.UNIT for x in words), cm.retained(words)
        )
        for b in keys:
            keys[b].add(rim.bins(sent[0], b))
    for b in keys:
        assert keys[b] == rim.short_table(b).keys()
        openings = {tuple(x << b for x in t) for t in product((2, 3), repeat=3)}
        assert keys[b].isdisjoint(openings)
        keys[b].update(openings)
    total = ties = 0
    for v, signs in product(rim.LAUNCH, rim.SIGNS):
        for _, raw in rim.extensions(v, signs, False):
            total += 1
            assert rim.bins(raw, 9) not in keys[9]
            ties += int(rim.bins(raw, 8) in keys[8])
    assert (total, ties) == (2097152, 4)


def test_refuse_ties():
    opening = (2,) * 9
    with pytest.raises(ValueError, match="opening"):
        cm.launch([opening, opening], 0)
    words = tuple(x * journal.UNIT for x in opening)
    with pytest.raises(ValueError, match="Indistinguishable"):
        cm.locate([opening], [words, words], 0)
    with pytest.raises(ValueError, match="deletion"):
        cm.locate([(0,) * 9], [words, tuple(-v for v in words)], 0)


def test_map():
    rows = map_trial.survey()
    if rows != json.loads(Path(__file__).with_name("contact_map.json").read_text()):
        pytest.fail("Changed contact predictions")
    for row in rows:
        assert row["bits"]["8"]["unresolved"] == 0
