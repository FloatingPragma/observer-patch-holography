"""An existing comparison supplies the private bit. Publishing it would spoil the test."""

from collections import Counter
import json
from pathlib import Path

import pytest

from ..janus import network
from . import joint, reversal, tag
from .test_tag import interval


def test_private_answer_at_fixed_public_opening():
    # Condition even on the two private directions that reach the last comparison.
    for p in network.ports:
        for w in network.ports:
            directions = [r[w] for r in joint.TURNS]
            counts = Counter()
            for u in directions:
                bit = network.side(p, u)
                for orientation in (-1, 1):
                    posted = directions.index(network.pole(u, -bit))
                    counts[posted, bit*orientation, bit] += 1
            assert len(counts) == 8
            for turn, mask, bit in counts:
                assert counts[turn, mask, bit] == counts[turn, mask, -bit] == 1


@pytest.mark.parametrize("level", [0, 1])
def test_same_start(level):
    seed = 18600000+level*1000
    baseline = reversal.settle(level, seed, 0, probe=False)
    for name in ("reused", "public"):
        actual = reversal.settle(level, seed, 0, probe=False, tagged=name)
        for a, b in zip(baseline, actual, strict=True):
            assert a[:3] == b[:3]
            assert a[3].received == b[3].received


@pytest.mark.parametrize("level", [0, 1])
def test_reset(level):
    data = json.loads(Path(__file__).with_name("reuse.json").read_text(encoding="utf-8"))
    assert len(data) == 4
    s, v = (1+1/5**0.5)/2, (1-1/5**0.5)/2
    for i, name in enumerate(("reused", "public")):
        row = tag.collect(level, name)
        assert row == data[2*i+level]
        for j, diff in enumerate((v, -3*v/5)):
            match, other = row["signs"][2*j:2*j+2]
            for cell, change in ((match, diff), (other, -diff)):
                lo, hi = interval(cell, s+i*change, 960)
                if level and not j:
                    opposite = s+(1-i)*change
                    assert hi < opposite or lo > opposite
            interval(tuple(map(sum, zip(match, other))), s, 960)
        if i:
            assert row["signs"][0][0] == 0
