"""Check the constraints without the candidate reader or the contact scheduler."""

from collections import Counter
from itertools import product
import json
from math import log, sqrt

import pytest

from ...janus_carry.trial import neighbours
from ...janus_echo.reader import distances
from .. import search, stationary
from ..test_patches import null_space
from . import reader, trial


def test_local_constraint():
    for width in range(1, 4):
        passive = set()
        for a, b in product(range(2), repeat=2):
            word = (a, a ^ b, a ^ b, a)*2
            passive.update(word[t:t+width] for t in range(4))
        missing = set(product(range(2), repeat=width)) - passive
        assert missing == ({(0, 1, 0), (1, 0, 1)} if width == 3 else set())


def test_boundary():
    # Compare exactly the visible part, even with arbitrary later products.
    for final in (0, 1):
        assert reader.observe([0, 0, 1, 1, final], [0, 0, 0, 1, 0], 1) == (0, 1, 1)
    with pytest.raises(ValueError, match="Incomplete"):
        reader.observe([0]*4, [0]*4, 1)
    with pytest.raises(ValueError, match="No compatible"):
        reader.candidates(neighbours(0), {i: int(i == 0) for i in range(20)})


def counts(near, h):
    d = distances(near, h)
    w = [int(j == h) for j in range(len(d))]
    for i in sorted(range(len(d)), key=d.__getitem__):
        w[i] += sum(w[j] for j in near[i] if d[j] < d[i])
    return d, w


def test_all_radii():
    for level, radius, histogram in ((0, 2, {2: 20}), (1, 6, {5: 20, 6: 60})):
        near = neighbours(level)
        kernel = null_space(search.responses(near, 1)[0], len(near))
        total = Counter()
        for h in range(len(near)):
            d, w = counts(near, h)
            for r in range(radius+1):
                mask = sum(1 << i for i in range(len(d)) if d[i] <= r and w[i] % 2)
                if not any(k and not mask & k for k in kernel):
                    total[r] += 1
                    break
        assert total == histogram


def test_complete_experiment():
    results = trial.collect()
    assert results == json.loads(trial.RECORD.read_text(encoding="utf-8"))
    assert results["count"] == 648
    for level, launch in enumerate((0x1F, stationary.MARKS)):
        near = neighbours(level)
        profile = [(v & launch).bit_count() % 2 for v in search.responses(near, 1)[0]]
        totals = Counter()
        for s in range(len(near)):
            d, ways = counts(near, s)
            for h in range(len(near)):
                if 1 <= d[h] <= (2, 8)[level]:
                    totals["odd" if ways[h] % 2 else "even"] += 1
                    if ways[h] % 2:
                        totals["changed"] += profile[s] ^ profile[h]
        for arm in ("empty", "control", "marked"):
            seen = results["cases"][arm+str(level)]["counts"]
            for name in ("odd", "even"):
                assert seen.get(name, 0) == totals[name]
            assert seen["nonzero"] == (totals["changed"] if arm == "marked" else 0)
            assert seen["misses"] == (totals["changed"] if arm == "control" else 0)

    scores = results["fresh"]
    for h in trial.HOMES:
        assert scores[str(h)] == 32
    for key, p in (("short", 1/6), ("long", 1/16)):
        n = scores[key]
        assert abs(scores[key+"_straight"]/n - p) <= sqrt(log(80)/(2*n))
