"""Preserve all opening counts, verify all 40 permutations and their receivers."""

from collections import Counter
import gzip
from itertools import product
import json

import numpy as np
import pytest

from . import reservoir as r, seats


@pytest.fixture(scope="module")
def runs():
    return dict(r.load())


def test_inputs_and_replay(runs, latch_archive_replay):
    cases = json.loads(gzip.decompress(r.BOOK.read_bytes()))["cases"]
    positions = (9, 5, 21, 33, 69)
    assert list(runs) == list(product(positions, (0, 1), (0, 1), (0, 1)))
    assert sum(len(h) for _, _, h in runs.values()) == 261
    for arm, (info, _, h) in runs.items():
        source = r.source(arm)
        rng = source(202612929)
        parent = seats.source((0, *arm[1:]))(202612929)
        initial = parent.integers(7, size=80)
        swapped = rng.integers(7, size=80)
        np.testing.assert_array_equal(np.sort(swapped), np.sort(initial))
        assert list(swapped[list(positions)]) == [
            3 if k == arm[0] else 0 for k in positions
        ]
        assert list(np.flatnonzero(initial != swapped)) == sorted(
            [9, arm[0]] if arm[0] != 9 else []
        )
        np.testing.assert_array_equal(rng.permutation(80), parent.permutation(80))
        for _ in range(len(h)):
            for shape in [(2, 120), (42, 4)]:
                np.testing.assert_array_equal(
                    rng.normal(size=shape), parent.normal(size=shape)
                )
        replay = r.law.simulate(1, 202612929, late=True, source=source)
        row = cases[r.fresh.name(arm)]
        assert r.packet.full_digest(replay) == row["full"]
        assert [s["receiver"] for s in row["seals"]] == list(range(80))
        assert info["stop_flags"][-1] != 3
        assert info["stop_flags"][:-1] == [3] * len(h)


def test_precursors_and_exterior_control(runs):
    branches = dict(seats.load())
    joint = Counter()
    extended = Counter()
    for arm, (info, tape, _) in runs.items():
        visits = tape["lab"][0]
        # Propagate the sets of possible opening influences through actual local
        # comparisons. A different first ballot could enlarge the precursor sets.
        prior = [{i} for i in range(80)]
        dependencies = {}
        for a, b in seats.front._contacts(visits):
            prior[a] = prior[b] = prior[a] | prior[b]
            for site in [a, b]:
                dependencies.setdefault(site, prior[site])
        assert dependencies[37] == {9, 11, 37}
        assert dependencies[8] == {9, 11, 8}
        words = r.read.words(info)[0, :, 0]
        earlier = branches[(int(arm[0] != 9), *arm[1:])][0]
        c, d = words[[37, 8]]
        np.testing.assert_array_equal([c, d], r.read.words(earlier)[0, [37, 8], 0])
        outside = tuple(k for k in [5, 21, 33, 69] if words[k] // 27 == 1)
        assert outside == (() if arm[0] == 9 else (arm[0],))
        joint[c, d] += 1
        extended[c, outside, d] += 1
    assert joint == {(40, 40): 8, (30, 40): 8, (28, 40): 8, (40, 30): 8, (40, 28): 8}
    assert Counter(d for c, outside, d in extended) == {40: 9, 30: 4, 28: 4}
    assert Counter(extended.values()) == {8: 1, 2: 16}
