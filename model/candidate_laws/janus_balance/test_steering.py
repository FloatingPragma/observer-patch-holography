"""Audit the delivered distributions and solve the missing setting without a tensor ansatz."""

from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import pytest

from . import joint_step, steering_prediction as solve, steering_trial
from .menu import dot


def data():
    return json.loads(Path(__file__).with_name("steering.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("control", [False, True])
def test_books(control):
    assert steering_trial.collect(control) == data()[int(control)]


def test_limits():
    g = 1/sqrt(5)
    for row in data():
        control = row["control"]
        neg, pos = row["reference"]
        assert neg+pos == 5120
        assert abs((pos-neg)/5120-g) < 2*sqrt(log(480)/(2*5120))
        pair, *others = row["pairs"]
        assert all(sum(counts) == 10240 for counts in row["pairs"])
        r, l = ((1-g)/2, .2) if control else (.2, 0)
        radius = sqrt(log(480)/(2*10240))
        assert abs(pair[0]/10240-(1-g)**2/4) < radius
        for both, _, leak, _ in others:
            assert abs((both+leak)/10240-r) < radius
            assert abs(leak/10240-l) < radius
            if not control:
                assert not leak
        upper, lower = solve.intervals(row)
        if control:
            assert max(lower) < 0 < upper
        else:
            assert upper < .09621 < .11912 < min(lower)


def test_native_extension():
    g = solve.G
    for b in solve.PORTS:
        weights = solve.expansion(b)
        for a in solve.PORTS:
            assert sum(v*dot(a, j) for v, j in zip(weights, (0, 5, 7), strict=True)) == dot(a, b)
            assert solve.product_mean(a, b) == solve.product_mean(b, a)
            # Independent hypothesis computed by conjugating the pair of questions.
            assert (solve.axial(a)[0], solve.axial(b)[0], solve.product_mean(a, b)) == (
                joint_step.moments(a, b))
    assert solve.product_mean(5, 5) == (3+2*g)/5


def test_conditional_inputs():
    ports = solve.PORTS

    def inner(x, y):
        return sum(a*b for a, b in zip(x, y, strict=True))/2

    vectors = {i: tuple(dot(i, a) for a in ports) for i in range(12)}
    conditional = {}
    for b, sign in product(ports, (-1, 1)):
        v = tuple(solve.conditional(a, b, sign) for a in ports)
        assert inner(v, v) == 1
        assert all(inner(v, vectors[i]) == x for i, x in zip(ports, v, strict=True))
        conditional[b, sign] = v
    assert len(set(conditional.values())) == 12
    assert {(key, p) for key, v in conditional.items() for p, w in vectors.items() if v == w} == {
        ((0, 1), 5), ((0, -1), 7), ((5, -1), 3), ((7, -1), 0)}
    # Minkowski inner products of the unnormalized conditional tables, computed
    # directly from all twelve alternatives on the two sides.
    mu = tuple(solve.axial(p)[0] for p in ports)
    norm = 1-inner(mu, mu)
    assert norm > 0
    for (a, i), (b, j) in product(conditional, repeat=2):
        scale = (1+i*solve.axial(a)[0])*(1+j*solve.axial(b)[0])
        cross = 1-inner(conditional[a, i], conditional[b, j])
        assert scale*cross == norm*(1-i*j*dot(a, b))
