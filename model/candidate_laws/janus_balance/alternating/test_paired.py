"""Bounds from the charts, from fresh questions and from complete deliveries."""

from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import pytest

from ...janus import network
from .. import audit
from . import law, pair_trial


def receipt():
    return json.loads(Path(__file__).with_name("paired.json").read_text(encoding="utf-8"))


def rank(vectors):
    basis = {}
    for value in vectors:
        while value:
            pivot = value.bit_length()
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


@pytest.mark.parametrize("level", [0, 1])
def test_one_report_recovery(level):
    near = audit.shells(level)[0]
    n = len(near)
    # Give each home two independent bits for its even triple.
    own = [[v << (2*h) for v in (1, 2, 3)] for h in range(n)]
    ranks = []
    for turn in (0, 1, 2):
        line = []
        for feedback in (None, 0, 1, 2):
            out = []
            for h, row in enumerate(near):
                inc = [own[j][near[j].index(h)] for j in row]
                for i in range(3):
                    a = inc[(i+turn-1) % 3] ^ inc[(i+turn+1) % 3]
                    out.append(a if feedback is None else a ^ own[h][(i+feedback) % 3])
            line.append(rank(out))
        ranks.append(line)
    if level:
        assert ranks == [[160, 118, 152, 152], [160, 152, 118, 152], [160, 152, 152, 118]]
    else:
        assert ranks == [[36, 28, 36, 36], [36, 36, 28, 36], [36, 36, 36, 28]]


@pytest.mark.parametrize("level", [0, 1])
def test_one_or_two_cuts(level):
    rows, target, weights, withheld = pair_trial.forecast(level)
    near, distances, end = audit.shells(level)
    assert end+1 == len(rows)
    assert distances[0][withheld] == target+1
    assert (weights >> (3*withheld) & 7).bit_count() == 2
    assert max(distances[0][i] for i in range(len(near))
               if weights & (7 << (3*i))) == target+1
    assert [rank(row.values()) for row in rows] == (
        [160, 160, 78, 160, 128, 56, 136, 160, 78, 128, 160, 56]
        if level else [40, 36, 18, 32, 40, 4]
    )
    for a, b in zip(rows[:-1], rows[1:], strict=True):
        assert rank([*a.values(), *b.values()]) == 2*len(near)


def test_one_route_and_two():
    for forward, p in product((False, True), network.ports):
        v = law.direction(p)
        x = law.inner(law.M, v)
        assert sum(i*(1+i*x)*law.inner(law.M, law.step(v, i, forward))
                   for i in (-1, 1))/2 == law.D
        assert sum(law.inner(law.direction(q), v) for q in network.ports) == 0
    for b in (-1, 1):
        # Both routes weak next if both leading signs are negative.
        total = sum(law.D*law.D for i in (-1, 1) if i < 0 and b*i < 0)
        assert 2*total == (1+b)*law.D*law.D


@pytest.mark.parametrize("index", range(4))
def test_settled_books(index):
    row = receipt()[index]
    assert pair_trial.collect(index//2, index % 2 == 0) == row
    if row["paired"]:
        assert row["errors"] == 0
    else:
        assert 0 < row["errors"] < row["size"]


def test_product_forecasts():
    c = ((3-2/sqrt(5))/5)**2/4
    radius = sqrt(2*log(80)/pair_trial.LIMIT)
    means = []
    for row in receipt()[2:]:
        assert sum(map(sum, row["pairs"])) == pair_trial.LIMIT == 36000
        mean = sum(b*(pos-neg-c*(pos+neg)) for b, (neg, pos)
                   in zip((-1, 1), row["pairs"], strict=True))/pair_trial.LIMIT
        assert abs(mean-(c if row["paired"] else 0)) <= radius
        if row["paired"]:
            assert mean-radius > 0
        means.append(mean)
    assert means[0]-means[1] > 2*radius


@pytest.mark.parametrize("level", [0, 1])
def test_boundary_and_loop_control(level):
    near, _, _ = audit.shells(level)
    opening = pair_trial.forecast(level)[0][0]
    zero = dict.fromkeys(opening, 0)
    # A vertex gradient on the links leaves every loop product unchanged.
    alternative = opening.copy()
    for j in near[0]:
        for k in near[j]:
            if k != 0:
                alternative[j, k] ^= 1
    pair_trial.check_cuts(near, opening, alternative)
    pair_trial.check_cuts(near, zero, zero)
    # A different opening can change the comparison on a loop.
    with pytest.raises(ValueError):
        pair_trial.check_cuts(near, zero, opening)
