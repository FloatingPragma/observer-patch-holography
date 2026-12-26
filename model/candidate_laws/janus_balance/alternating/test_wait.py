"""Audit the two-hand control, the count cutoff and all sealed releases."""

import json
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from ...janus import network
from .. import return_rule, sign_channel
from ..exact import Q, ROOT
from . import echo, law, wait_reader as reader, wait_replay, waiting


def data():
    return json.loads(Path(__file__).with_name("wait.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("level", [0, 1])
def test_wait_books(level):
    assert wait_replay.collect(level) == data()[level]


def test_distinct_preparation_and_copies():
    books = waiting.settle(0, 17)
    with pytest.raises(ValueError):
        wait_replay.inspect(0, 18, books, wait_replay.Counter())
    with pytest.raises(ValueError):
        wait_replay.inspect(0, 17, books[:-1], wait_replay.Counter())


def test_advance_probability_and_average_on_every_ray():
    p = waiting.RATE
    assert p == (3+law.G)/4
    pages = []
    for u, weight in enumerate(wait_replay.poles(1)):
        a, b = (network.side(q, u) for q in (0, 1))
        pages.append((waiting.janus.Page(a, 1, b, a*b), weight))
    assert sum(a*b for (x, a), (y, b) in product(pages, repeat=2)
               if waiting.active(x, y)) == p
    for hand, reverse in product((0, 1), (False, True)):
        frame = echo.frame(hand, 2 if reverse else 0)
        inverse = tuple(frame.index(k) for k in network.ports)
        for q in network.ports:
            v = law.direction(q)
            w = waiting.advance(v, hand, reverse)
            assert law.inner(w, w) == 1
            base = echo.rechart(v, inverse)
            raw = echo.rechart(law.transport(base, not reverse), frame)
            assert law.mix(1-p, v, p, w) == raw
            expected = echo.rechart(w, inverse)
            assert law.inner(expected, law.M) == law.inner(base, law.M)


def test_cycle_characters():
    for hand in (0, 1):
        def cycle(v):
            return waiting.advance(waiting.advance(v, hand, False), hand, True)

        value = sum(law.inner(cycle(law.direction(p)), law.direction(p))
                    for p in return_rule.PORTS)/2-1
        assert value == ((-126+48*ROOT)/121, (-158-32*ROOT)/121)[hand]
        norm = value.a**2-5*value.b**2
        assert norm == (Q(36)/121, Q(164)/121)[hand]
        disc = value*value-4
        assert disc.a**2-5*disc.b**2 == (Q(16384)/14641, Q(20480)/14641)[hand]


def test_all_reachable_replies():
    for hand in (0, 1):
        v = law.direction(1)
        for n in range(9):
            assert v == wait_replay.response(hand, n)
            for q in return_rule.PORTS:
                rule = waiting.probe(v, q)
                weights = sign_channel.counts(len(rule)-1)
                assert len(rule) <= 16
                assert 2*sum(x*y for x, y in zip(rule, weights, strict=True))-1 == (
                    law.inner(v, law.direction(q)))
            v = waiting.advance(v, hand, n % 2 == 1)


@pytest.mark.parametrize("joint,cut", [(False, 7), (True, 14)])
def test_exact_first_alias(joint, cut):
    weights = reader.relation(joint)
    assert len(weights) == cut+1 and weights[-1] == 1 and sum(weights) == 0
    assert sum(i*x for i, x in enumerate(weights)) != 0
    # Verify the witness in every original coordinate, outside the elimination.
    rows = []
    for n in range(len(weights)):
        x, y = ((Q(1), *wait_replay.response(h, n)) for h in (0, 1))
        rows.append([a*b for a in x for b in y] if joint else x+y)
    for col in zip(*rows, strict=True):
        assert sum(a*b for a, b in zip(col, weights, strict=True)) == 0


@pytest.mark.parametrize("level", [0, 1])
def test_holdout(level):
    row = data()[level]
    result = reader.report(row)
    k = (4, 8)[level]
    assert result["samples"] == (15360, 23040)[level]
    p, b = reader.columns(k)
    np.testing.assert_allclose(p.sum(axis=1), 1)
    np.testing.assert_allclose(b @ p.T, np.eye(k+1), atol=1e-12)
    estimate, r = result["inferred"], result["radius"]
    for target in ("forecast", "revealed"):
        assert np.all(abs(estimate-result[target]) < r)
    assert np.all(estimate[-2:] > r[-2:])
    rate, target, radius = result["rate"]
    assert abs(rate-target) < radius
    score, target, control, radius = result["control"]
    assert abs(score-target) < radius < abs(score-control)


def test_tilts_on_one_chart_and_the_same_exposures():
    bands = []
    for n, score, target, radius in reader.port_bands(data()[0]):
        assert n > 0 and abs(score-target) < radius
        bands.append((max(-1, score-radius), min(1, score+radius)))
    ratios = []
    for (a, b), (c, d) in (bands[:2], bands[2:]):
        assert b < 1
        ratios.append(((1-d)/(1-a), (1-c)/(1-b)))
    assert ratios[0][0] > ratios[1][1]
