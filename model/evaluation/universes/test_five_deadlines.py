"""Audit the compact Universes extract and the disjoint-pair deadline."""

from itertools import combinations
import json

import pytest

from . import five_deadlines as five


def test_all_placements():
    assert five.PAIRS == ("AB", "AC", "AD", "AE", "BC", "BD", "BE", "CD", "CE", "DE")
    assert {k: (v.count(10), len(v)) for k, v in five.COVERAGE.items()} == {
        (4, "single"): (0, 16), (4, "opposite"): (10, 16),
        (5, "single"): (0, 8), (5, "opposite"): (5, 8),
        (202, "single"): (0, 4), (202, "opposite"): (0, 4),
    }
    assert set(five.CREDITS) == {
        (level, seed) for level, seeds in five.SEEDS.items()
        for seed, n in zip(seeds, five.COVERAGE[level, "opposite"], strict=True) if n == 10
    }


def test_first_credit_after_which_no_disjoint_pair_remains():
    for row in five.CREDITS.values():
        first, second = five.deadlines(row)
        for t in sorted(set(row)):
            later = [e for e, d in zip(five.PAIRS, row, strict=True) if d > t]
            if all(len(set(a + b)) < 4 for a, b in combinations(later, 2)):
                assert first == t
                break
        assert first < second == sorted(row)[-1]
    assert five.deadlines(five.CREDITS[5, 3]) == (205, 259)
    # The four latest pages can share one source. Credit ties also count.
    assert five.deadlines((7, 7, 7, 7, 3, 3, 3, 3, 3, 3)) == (3, 7)
    assert five.deadlines((7,)*10) == (7, 7)


def test_archive_guards():
    with pytest.raises(ValueError, match="SHA-256"):
        five.verify(b"{}")
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        json.loads('{"AB": {}, "AB": {}}', object_pairs_hook=five.unique)
    with pytest.raises(ValueError, match="ten positive"):
        five.deadlines((1,)*9)
    with pytest.raises(ValueError, match="ten positive"):
        five.deadlines((1,)*9 + (True,))
    row = dict(level=4, seed=1, mode="opposite", readers=[["0", 0]],
               sources=[[str(i), 0] for i in range(5)],
               pages={"AB": {"id": "41"}, "AC": {"id": "41"}})
    with pytest.raises(ValueError, match="repeated page"):
        five.extract([row])
    row["pages"]["AC"]["id"] = "42"
    with pytest.raises(ValueError, match="Repeated or unknown case"):
        five.extract([row, row])
    with pytest.raises(ValueError, match="Missing cases"):
        five.extract([row])
