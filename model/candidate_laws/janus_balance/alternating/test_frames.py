"""Audit signs, both lifts of each loop and the conditional frame bound."""

import json
from math import cos, log, pi, sqrt
from pathlib import Path

import networkx as nx
import pytest

from ...janus import network
from .. import audit
from ..exact import Q
from . import frames, law


def data():
    return json.loads(Path(__file__).with_name("frames.json").read_text(encoding="utf-8"))


def test_lifts():
    near = audit.shells(0)[0]
    graph = nx.from_dict_of_lists(dict(enumerate(near)))
    cycles = frames.cycles()
    independently = {frozenset(c) for c in nx.simple_cycles(graph, length_bound=8)
                     if len(c) == 8}
    assert {frozenset(h for h, j in loop) for loop in cycles} == independently
    assert len(cycles) == len(independently) == 30
    for loop in cycles:
        for parity in (0, 1):
            lift = [(j, h) if i % 2 == parity else (h, j)
                    for i, (h, j) in enumerate(loop)]
            assert len({h for h, j in lift}) == len({j for h, j in lift}) == 4
            for index in (0, 1):
                assert all(sum(x[index] == e[index] for x in lift) == 2 for e in lift)


def test_native_moments():
    assert law.inner(law.M, frames.T) == 0
    assert frames.C == (1-law.D)*(1-law.G*law.G/law.D)/6
    assert sum(frames.projection(q)*frames.projection(q) for q in network.ports)/24 == frames.C
    for turned in (-1, 1):
        expectation = Q()
        for sign in (-1, 1):
            v = law.responses(1, True, sign)
            assert law.inner(v, frames.T)*(1+sign*law.G) == 6*frames.C
            if turned < 0:
                v = law.mix(2*law.inner(law.M, v)/law.D, law.M, -1, v)
            for q in network.ports:
                expectation += (1+sign*law.G)*frames.projection(q)*law.inner(v, law.direction(q))/48
        assert expectation == turned*frames.C


@pytest.mark.parametrize("arm", ["turn", "settings"])
@pytest.mark.parametrize("batch", range(8))
def test_settled(arm, batch):
    row = data()
    assert row["atlas"] == network.levels()[0][1].mesh[0]["native_sha256"]
    assert frames.collect(arm, batch) == row["arms"][arm][batch]


def scalar(x):
    return float(x.a)+sqrt(5)*float(x.b)


def statistics(rows):
    c = scalar(frames.C)
    t = log(80)
    weight = sum(row["weight"] for row in rows)
    squares = sum(row["squares"] for row in rows)
    v = c*(1+2*c)*squares
    b = (sqrt(6*c)+c)*max(row["largest"] for row in rows)
    centre = b*t/3
    radius = (centre+sqrt(centre*centre+2*v*t))/(weight*c)
    score = sum(scalar(Q(a, b)/d) for a, b, d in (row["score"] for row in rows))
    return weight, sum(row["signed"] for row in rows)/weight, score/(weight*c), radius


def test_frame_alternative():
    for arm, rows in data()["arms"].items():
        assert len(rows) == 8
        weight, control, result, radius = statistics(rows)
        assert weight > 0 and weight % 16 == 0
        assert abs(result-(1 if arm == "turn" else control)) <= radius
        if arm == "turn":
            assert result-radius > cos(pi/8)
