"""Check angular decay, no erasure of failed cases, and every directed path."""

import json
from itertools import product
from math import log, sqrt
from pathlib import Path

import pytest

from ...janus import network
from ..exact import Q, ROOT
from . import law, route_trial, routed


def data():
    return json.loads(Path(__file__).with_name("routed.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("level", [0, 1])
def test_full_books(level):
    assert route_trial.collect(level) == data()[level]


@pytest.mark.parametrize("level", [0, 1])
def test_route_structure(level):
    end, control = route_trial.routes(level)
    size = 60*4**level
    assert len(end) == size and len(control) >= size//3
    assert len(set(control.values()) | {end[a] for a in control}) == 2*len(control)
    assert route_trial.periods(level, False) == {10*(level+1): size}
    assert route_trial.periods(level, True) == ({5: 60} if not level else {5: 60, 6: 180})


def signal(p):
    return law.inner(law.M, law.direction(p))


def test_nonselective_recursion():
    for forward, p in product((False, True), network.ports):
        v = law.direction(p)
        x = signal(p)
        assert law.inner(law.M, law.transport(v, forward)) == x
        fresh = sum(law.inner(v, law.direction(q))*signal(q) for q in network.ports)/12
        assert fresh == x/3
        assert sum((1+i*x)*law.inner(law.M, law.step(v, i, forward))
                   for i in (-1, 1))/2 == x
    # Squared maximum norm of a signed sum of the six distinct axes.
    norm = Q()
    for signs in product((-1, 1), repeat=6):
        norm = max(norm, sum(a*b*law.direction(u)[j]
                             for a, u in zip(signs, (0, 1, 7, 10, 11, 5), strict=True)
                             for j, b in enumerate(signs)))
    assert norm == (1+ROOT)*(1+ROOT)


def test_registered_scores():
    g = 1/sqrt(5)
    variance = (3-2*g)/15-g*g/9
    for level, row in enumerate(data()):
        assert sum(map(sum, row["arrived"])) <= len(route_trial.routes(level)[0])*row["size"]
        for arm in ("arrived", "fixed"):
            n = sum(map(sum, row[arm]))
            x = [float(signal(p).a)+sqrt(5)*float(signal(p).b) for p in network.ports]
            mean = sum(m*sum(r) for m, r in zip(x, row[arm], strict=True))/n
            score = sum((m-g/3)*(r[2]-r[0]) for m, r in zip(x, row[arm], strict=True))/n
            width = sqrt(2*log(240)/n)
            radius = (.6+g/3)*width
            if arm == "arrived":
                assert abs(mean-g/3) <= .6*width
                assert abs(score-7*variance/24) <= radius
                assert 0 < score-radius and score+radius < variance
            else:
                assert abs(score) <= radius


def test_reject_unknown_chart_and_short_header():
    with pytest.raises(ValueError):
        routed.settle(2, 0)
    with pytest.raises(ValueError):
        routed.pack(law.Record(1, True, 12), None)
