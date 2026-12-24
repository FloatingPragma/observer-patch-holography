"""Audit on the actual signed releases and independently count their extensions."""

from collections import Counter
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np
import pytest
from flint import arb, ctx

from ..hinge import law
from ..hinge.screen import Screen
from . import coincidence, journal, native_hand, stock

RECEIPT = json.loads(Path(__file__).with_name("stock.json").read_text())


@pytest.mark.parametrize(
    "record", RECEIPT["populations"], ids=lambda row: str(row["level"])
)
def test_population(record):
    if stock.population(record["level"]) != record:
        pytest.fail("Changed counts of delivered records or next replies")


def rank(columns):
    pivots = {}
    for x in columns:
        while x:
            k = x.bit_length() - 1
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


@pytest.mark.parametrize("level", [0, 1, 2])
def test_opening_rank(level):
    s = Screen(level)
    _, chart = native_hand.ports(s)
    base = law.opening(s, 14170960 + level)

    def bits(op):
        first = np.array(journal.initial(s, chart, op))
        return first[:, :3] < 0, abs(first) == 3

    x, y = bits(base)

    def pack(a):
        return int.from_bytes(np.packbits(a).tobytes(), "little")

    sides = []
    masks = []
    for h, k in zip(*s.sides(), strict=True):
        flipped = base.copy()
        flipped[h, k] *= -1
        flipped[s.across[h, k], s.back[h, k]] *= -1
        a, b = bits(flipped)
        sides.append(pack(a ^ x))
        masks.append(pack(b ^ y))
    assert rank(sides) == s.n_homes - 1
    assert rank(masks) == s.n_corners - 1
    joint = [(a << (9 * s.n_homes)) | b for a, b in zip(sides, masks, strict=True)]
    assert rank(joint) == len(sides)
    distances = stock.distance(s, 0)
    for k in range(max(distances.values()) + 1):
        inside = {h for h, r in distances.items() if r <= k}
        near, visible = stock.region(s, inside)
        keep = np.array([i in inside for i in range(s.n_homes)])
        signs = pack(np.repeat(keep, 3))
        votes = pack(np.repeat(keep, 9))
        assert rank(x & signs for x in sides) == len(near) - 1
        assert rank(x & votes for x in masks) == min(len(visible), s.n_corners - 1)


def test_weighted_parity():
    # Multiply (1 + y x^degree) for each hidden corner, reducing y^2=1.
    for n5, n6 in [(0, 0), (12, 0), (12, 30), (12, 150), (7, 117)]:
        poly = Counter({(0, 0): 1})
        for d in [5] * n5 + [6] * n6:
            poly.update({(n + d, 1 - p): v for (n, p), v in poly.items()})
        for total in range(-1, 5 * n5 + 6 * n6 + 2):
            for parity in [0, 1]:
                assert stock.counts(n5, n6, total, parity) == poly[total, parity]
    # At budget 60 there are two even alternatives after conditioning
    # on parity, not a separately fixed count for each degree.
    assert stock.counts(12, 30, 60, 0) == 1 + comb(30, 10)
    with pytest.raises(ValueError, match="No compatible"):
        stock.forecast([5] * 12, 10, {0: 1, 1: 1, 2: 1}, {3})


def test_same_insides_different_prices():
    result = stock.transfer()
    if result != RECEIPT["transfer"]:
        pytest.fail("Changed fixed-square comparison")
    trials = result["placements"]
    dark, edge, centre, rim, both = (
        trials[k] for k in ("hidden", "edge", "centre", "rim", "both")
    )
    assert dark["inside_square"] == edge["inside_square"] == 0
    assert edge["changed_wave"] == [5]
    assert centre["inside_square"] == rim["inside_square"] == 150
    assert centre["first_moment"] < rim["first_moment"]
    assert centre["unseen_choices"] == rim["unseen_choices"] == edge["unseen_choices"]
    assert dark["unseen_choices"] > edge["unseen_choices"] > both["unseen_choices"]
    assert (
        dark["unseen_choices"] * both["unseen_choices"] != centre["unseen_choices"] ** 2
    )
    assert all(
        x < y
        for x, y in zip(
            result["distances"]["102"], result["distances"]["42"], strict=True
        )
    )
    assert min(result["distances"]["46"]) > result["version"]


def test_first_change_is_a_coincidence():
    result = coincidence.trial()
    if json.loads(json.dumps(result)) != json.loads(
        Path(__file__).with_name("coincidence.json").read_text()
    ):
        pytest.fail("Changed histories or witness homes")
    assert result["first_possible"] == 5
    for audit in result["releases"]:
        assert 15 in audit["first_differences"] and len(audit["first_differences"]) == 8
    # Enumerate placements without the budget formula. At first contact a
    # receiver reads the three senders' corners, then the union grows.
    s = Screen(2)
    sites = [v for v, d in enumerate(stock.corners(s)) if d == 6]
    visible = set()
    wave = {15}
    for _ in range(6):
        wave.update({j for h in wave for j in s.across[h]})
        visible.update(s.homes[list(wave)].flat)
    hidden = set(sites) - visible
    abcd = result["marks"]
    a, b, c, d = abcd
    assert a in visible and b in visible and {c, d} <= hidden
    pairs = [(a, b), (c, d), (a, d), (b, c)]

    def key(pair):
        return tuple(sorted(visible.intersection(pair)))

    weights = Counter(key(row) for row in combinations(sites, 2))
    changes = {key(p): sign for p, sign in zip(pairs, [1, 1, -1, -1], strict=True)}
    assert len(changes) == 4
    assert [weights[key(p)] for p in pairs] == result["releases"][0]["choices"]
    assert sum(weights.values()) == 11175
    # Integrate the perturbation with exact rational weights. Check the
    # interior entropy and exterior prediction independently by intervals.
    with ctx.workprec(120):

        def entropy(t):
            masses = [
                (arb(n) + changes.get(k, 0) * t) / 11175 for k, n in weights.items()
            ]
            return -sum(x * x.log() for x in masses)

        base = entropy(0)
        price = (arb(216) / 107).log()
        for direction in [-1, 1]:
            step = arb(direction) / 4
            response = entropy(step) - base
            coincidence_shift = step / 11175
            residual = price * coincidence_shift - response
            assert direction * response > 0
            assert 0 < residual < abs(coincidence_shift) / 2
