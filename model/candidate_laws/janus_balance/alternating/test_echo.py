"""Exact response constraints, full sealed-book replays and held forecasts."""

from collections import Counter
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import pytest

from ...janus import network
from .. import return_rule
from ..exact import Q, ROOT
from . import echo, echo_trial, law


def data():
    return json.loads(Path(__file__).with_name("echo.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("level,part", product(range(2), range(4)))
def test_replay(level, part):
    assert echo_trial.collect(level, part) == data()[4*level+part]


def test_reader_rejects_wrong_preparation_or_direct_receipt():
    books = echo.settle(0, 174)
    with pytest.raises(ValueError):
        echo_trial.inspect(0, 175, books, Counter())
    altered = list(books[0])
    altered[2] = altered[2]._replace(received=())
    with pytest.raises(ValueError):
        echo_trial.inspect(0, 174, (tuple(altered), *books[1:]), Counter())


def test_calibrations_and_unique_cancelling_turn():
    assert tuple(network.frames.R[0]) == return_rule.PORTS[1:]
    flips = [u for u in network.frames.turns
             if echo.rechart(law.M, u) == tuple(-x for x in law.M)]
    assert flips == [echo.FLIP]
    bases = {echo.frame(h, k) for h in range(2) for k in (0, 2)}
    assert len({u[5] for u in bases} | {u[6] for u in bases}) == 6
    for tri in echo.FACES:
        assert max(sum(law.inner(law.direction(p), law.direction(q)) for q in tri)
                   for p in network.ports) == 1+2*law.G


def pair(v, frame, i, j):
    second = tuple(frame[k] for k in echo.FLIP)
    a = 1+i*law.inner(echo.rechart(law.M, frame), v)
    w = echo.transfer(v, frame, i, True)
    b = 1+j*law.inner(echo.rechart(law.M, second), w)
    return a*b/4, echo.transfer(w, second, j, False)


def cycle(v, u):
    return pair(pair(v, echo.IDENTITY, 1, 1)[1], u, 1, 1)[1]


def trace_minus_one(action):
    return sum(law.inner(law.direction(p), action(law.direction(p)))
               for p in return_rule.PORTS)/2-1


def test_echo_on_all_native_inputs_and_both_signs():
    for frame in {echo.frame(h, k) for h in range(2) for k in (0, 2)}:
        for p in network.ports:
            v = law.direction(p)
            a, w = pair(v, frame, 1, 1)
            assert a == (1-law.D)/4
            assert pair(v, frame, -1, -1) == (a, w)
            assert law.inner(w, w) == 1
            assert sum(pair(v, frame, i, -i)[0] for i in (-1, 1)) == 1-2*a


def test_rotation_characters_and_the_deceptive_swap():
    t = trace_minus_one(lambda v: pair(v, echo.IDENTITY, 1, 1)[1])
    assert t == -1+2*law.G == 4*law.C*law.C/(1-law.D)-2
    swap, = (u for u in network.frames.turns if u[0] == 1 and u[1] == 0)
    perm = tuple(next(q for q in network.ports
                      if cycle(law.direction(p), swap) == law.direction(q))
                 for p in network.ports)
    assert perm in network.frames.turns
    assert perm[1] == 11 and swap[perm[swap[1]]] == 1
    assert trace_minus_one(lambda v: cycle(v, swap)) == -(1+ROOT)/2


def norm(q):
    return q.a*q.a-5*q.b*q.b


def test_two_frequencies_and_challenge_values():
    v = law.direction(1)
    for h in (0, 1):
        u = echo.frame(h, 2)
        t = trace_minus_one(lambda z: cycle(z, u))
        assert t == (-(17+ROOT)/10, -Q(6)/5)[h]
        assert norm(t) == (Q(71)/25, Q(36)/25)[h]
        assert norm(t*t-4) == (Q(341)/625, Q(4096)/625)[h]
        w = cycle(v, u)
        a = law.inner(w, v)
        b = law.inner(cycle(w, u), v)
        assert a == (-ROOT/25, -(5+4*ROOT)/25)[h]
        assert b == ((90+11*ROOT)/125, (5-16*ROOT)/125)[h]
        assert 1-b == (2+t)*(1-a)
        assert sorted(law.inner(w, law.direction(p)) for p in echo.FACES[h]) == [
            (5+4*ROOT)/25, 9*ROOT/25, (20+ROOT)/25]


def interval(n, mean, target, span=2):
    radius = span*sqrt(log(400)/(2*n))
    assert abs(mean-target) <= radius
    return max(-1, mean-radius), min(1, mean+radius)


def test_registered_joint_bands():
    g = 1/sqrt(5)
    success = (1-(3-2*g)/5)/2
    face = (25+14*sqrt(5))/75
    ratios = []
    for h, name in enumerate(("X", "Y")):
        bands = []
        for level in range(2):
            rows = [r[name] for r in data() if r["level"] == level]
            n = sum(sum(r["pairs"]) for r in rows)
            passed = sum(r["pairs"][-1] for r in rows)
            assert n == 61440
            interval(n, passed/n, success**(2+2*level), 1)
            counts = Counter()
            for row in rows:
                for q, signs in row["probes"].items():
                    assert int(q) == 1 or (not level and int(q) in echo.FACES[h])
                    for w, count in zip((-1, 1), signs, strict=True):
                        counts[q == "1", w] += count
            assert counts.total() == passed
            for axis in (True,) if level else (True, False):
                samples = counts[axis, 1]+counts[axis, -1]
                mean = 2*counts[axis, 1]/samples-1
                if axis:
                    target = ((-g/5, -(5+4*sqrt(5))/25),
                              ((90+11*sqrt(5))/125, (5-16*sqrt(5))/125))[level][h]
                    bands.append(interval(samples, mean, target))
                else:
                    assert interval(samples, mean, face)[0] > (1+2*g)/3
        (a, b), (c, d) = bands
        assert b < 1
        ratios.append(((1-d)/(1-a), (1-c)/(1-b)))
    assert ratios[0][1] < ratios[1][0]
