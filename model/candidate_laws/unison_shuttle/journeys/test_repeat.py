"""Rebuild the carrier groups by propagating every identity forward from scratch."""

from collections import Counter, defaultdict
import json

import numpy as np

from . import repeat
from .survey import HERE, SEEDS, load


def test_same_identity():
    saved = json.loads((HERE / "repeat.json").read_bytes())
    assert repeat.run() == saved
    comparisons = Counter()
    unique = Counter()
    contributing = Counter()
    homes = set()
    for seed in SEEDS:
        parent, q, trips = load(seed)
        ids = np.full(len(q), -1)
        last = {}
        for t, row in enumerate(q):
            current = {}
            for i in np.flatnonzero(row):
                p = parent[t, i]
                current[i] = last[p] if p >= 0 else t * len(row) + i
            ids[t] = current.get(0, -1)
            last = current
        groups = defaultdict(list)
        first = {}
        roots = []
        pairs = {}
        for trip in trips:
            start = trip["start"]
            duration = len(trip["homes"]) - 1
            k = ids[start - 1]
            assert k >= 0 and ids[start + duration - 1] == k
            roots.append(first.setdefault(k, start))
            for dest in set(trip["homes"]) - {0}:
                seq = groups[k, dest]
                if seq:
                    old, before = seq[-1]
                    result = int(np.sign(duration - before))
                    comparisons[result] += 1
                    contributing[seed, k] += 1
                    homes.add((seed, dest))
                    pairs[old, start] = result
                seq.append((start, duration))
        unique.update(pairs.values())
        expected = saved["histories"][seed]
        assert roots == expected["roots"]
        assert sum(len(v) > 1 for v in groups.values()) == expected["repeated_pairs"]
    assert len(homes) == 151 and len(contributing) == 9
    assert max(contributing.values()) == 306
    assert comparisons == {1: 125, -1: 225, 0: 2}
    assert unique == {1: 34, -1: 46, 0: 2}
