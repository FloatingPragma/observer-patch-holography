"""A common mask can hide correlations from both separate clock calibrations."""

from collections import Counter
import json
from pathlib import Path

import pytest

from ..janus import network
from . import joint, menu, pair, reversal, six
from .exact import Q, ROOT
from .test_tag import interval


G = ROOT/5
S = (1+G)/2
WORDS = ((0, 1), (0, 1, 8))


def test_opening_symmetry():
    # The first input is uniform. At every aim the announced turn, mask and
    # private sign have the same probabilities, independently of the aim.
    for w in network.ports:
        counts = Counter()
        for p in network.ports:
            for turn in joint.TURNS:
                v = turn[w]
                bit = network.side(p, v)
                left = v if bit < 0 else network.opp[v]
                tag = next(i for i, t in enumerate(joint.TURNS) if t[w] == left)
                for orientation in (-1, 1):
                    counts[tag, bit*orientation, bit] += 1
        assert len(counts) == 16 and set(counts.values()) == {6}


def weights(coupled):
    mass = Counter()
    for bit in (1, -1):
        for a in menu.AXES:
            mass[pair.directions(bit, (a,), coupled)] += (1-joint.DOUBLE)/12
        for axes in joint.PAIRS:
            mass[pair.directions(bit, axes, coupled)] += joint.DOUBLE/30
    return mass


def prediction(coupled, changed):
    a, b = WORDS if changed else ((), ())
    u, v = [six.contrast(i, 1, a) for i in (4, 5)]
    x, y = [six.contrast(i, 8, b) for i in (1, 7)]
    product = (1-G)*(u-v)*(x-y)/4 if coupled else Q()
    assert u+v == 0
    assert S*x+(1-S)*y == menu.dot(1, 8) == menu.dot(7, 8)
    if coupled and changed:
        assert product == (30+22*ROOT)/625
    else:
        assert product == 0
    return Q(), menu.dot(1, 8), product


@pytest.mark.parametrize("coupled", [False, True])
def test_two_sharp_outputs(coupled):
    mass = weights(coupled)
    assert sum(mass.values()) == 1
    assert mass[4, 1]+mass[5, 1] == S
    assert 2*mass[4, 1] == (1 if coupled else S)
    assert 2*mass[5, 1] == (G if coupled else S)
    assert 2*(mass[4, 1]+mass[4, 7]) == 1
    assert len(mass) == (3 if coupled else 4)
    for j in network.ports:
        a, b = WORDS
        first = sum(m*six.contrast(u, j, a) for (u, _), m in mass.items())
        second = sum(m*six.contrast(v, j, b) for (_, v), m in mass.items())
        assert first == (menu.dot(4, j)+menu.dot(5, j))/2
        assert second == S*menu.dot(1, j)+(1-S)*menu.dot(7, j)
    for d in (-1, 1):
        for changed in (False, True):
            a, b = WORDS if changed else ((), ())
            sums = [Q(), Q(), Q()]
            for (p, q), weight in mass.items():
                x = d*six.contrast(network.pole(p, d), 1, a)
                y = d*six.contrast(network.pole(q, d), 8, b)
                for i, value in enumerate((x, y, x*y)):
                    sums[i] += weight*value
            assert tuple(sums) == prediction(coupled, changed)
    baseline = reversal.settle(1, 18700000, 0, probe=False)
    for x, y in zip(pair.settle(18700000, 0, coupled), baseline, strict=True):
        assert x[:2] == y[:2]


def test_two_clocks():
    data = json.loads(Path(__file__).with_name("pair.json").read_text(encoding="utf-8"))
    assert len(data) == 2
    bounds = []
    for arm in (False, True):
        row = pair.collect(arm)
        assert row == data[arm]
        counts = row["signs"]
        assert sum(map(sum, counts)) == 3*80*192
        for j in range(2):
            for i, expected in enumerate(prediction(arm, bool(j))):
                value = float(expected.a)+float(expected.b)*5**0.5
                bounds.append(interval(counts[3*j+i], value, 480))
    assert bounds[5][1] < bounds[11][0]
