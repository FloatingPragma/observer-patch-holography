"""Check the copy budget and the three-home detector independently of the bit search."""

from itertools import product
import json
from math import comb
from random import Random

import numpy as np
import pytest

from . import alignment as a, contact, joint as j


@pytest.fixture(scope="module")
def bank():
    data = json.loads(a.TRACE.read_bytes())
    return data, j.replay(data)


def test_scored_copies_and_controls(bank):
    _, result = bank
    assert result["copies"] == 7123
    for name in ("biased", "uniform"):
        for two in result["controls"][name]:
            for row in two:
                assert row == dict(matches=1, correct=True, certified=True, held=16, damaged=0)
    for two in result["controls"]["frozen"]:
        for row in two:
            assert row == dict(matches=2500, damaged=2500)
    assert comb(64, 5) > 100*j.FALSE > comb(64, 4)
    assert j.FALSE == 39984
    assert 8**16 > 100*j.FALSE*3**16


def independent(table, origins, stride, proposal):
    """Scalar greedy witness sum for one specified alternative."""
    upper = 6
    for index in (0, 2):
        steps = np.abs(np.diff(table[index], axis=0))
        upper += min(int(steps[0::2].max()), int(steps[1::2].max()))
    (x, v), (y, w) = proposal
    choices = []
    for n in range(32):
        stops = [144+x-origins[0]+v*n, 144+n*stride, 144+y-origins[1]+w*n]
        floor = [0]
        for home, t in enumerate(stops):
            if stops.count(t) == 1:
                floor.append(2*abs(int(table[home, t, 0]))-upper-2)
        choices.append((max(floor), set(stops)))
    seen = set()
    strength = 0
    for weight, hit in sorted(choices, key=lambda item: -item[0]):
        if not (hit & seen):
            strength += weight
            seen |= hit
    return strength


def test_scalar_replay_of_limiting_alternatives(bank):
    data, result = bank
    origins = Random(23)
    for group, row, cases in zip(data["groups"], a.run(data), result["rows"], strict=True):
        table = a.packets(group)
        for stride, (lower, proposal) in enumerate(cases, 1):
            assert independent(table, row["offsets"], stride, proposal) == lower
            assert lower*result["copies"] >= 16*j.DEN
            for _ in range(30):
                trial = origins.choices(a.OPTIONS, k=2)
                if trial != [(x, stride) for x in row["offsets"]]:
                    assert independent(table, row["offsets"], stride, trial) >= lower


def test_endpoint_saturation_is_an_admissible_four_arm_law(bank):
    for group in bank[0]["groups"]:
        table, _, _ = contact.paired(a.packets(group))
        d = table[:, :, 0]/2e6
        mix = abs(d)/4
        mix[1] = 1-mix[0]-mix[2]
        plus, minus = mix+d/4, mix-d/4
        for arm in (plus, minus):
            assert np.min(arm) >= 0 and np.max(arm) <= 1
            assert np.max(abs(arm.sum(axis=0)-1)) < 1e-14
        assert np.max(abs(2*(plus-minus)-d)) < 1e-14


def test_bit_reader_equal_to_explicit_single_copy_check():
    rng = np.random.default_rng(9541)
    n = 7
    labels = rng.integers(0, 3, size=(241, n))
    answers = (np.arange(3)[:, None, None] == labels[None, :, :]).astype(int)
    strips = a.windows(answers, (6, 8), 2)
    fits = j.matches(tuple(m @ (1 << np.arange(n)) for m in strips), n)
    expected = []
    for left, right in product(a.OPTIONS, repeat=2):
        x, v = left
        y, w = right
        total = strips[0][x::v][:32]+strips[1]+strips[2][y::w][:32]
        if np.all(total == 1):
            expected.append((left, right, False))
    assert fits == expected == [((6, 2), (8, 2), False)]
