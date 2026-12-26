"""Audit the two-page detector, the signed recurrence and its unbounded tail."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
import json
from math import log, sqrt
from pathlib import Path
from random import Random

import pytest

from ..janus import network
from . import return_rule as rule, return_trial
from .exact import Q
from .menu import dot
from .sign_channel import compile_reply, counts
from .steering_prediction import G, PORTS

SIGNS = (-1, 1)
TRIPLES = tuple(product(SIGNS, repeat=3))


def test_replay_and_bounds():
    row = json.loads(Path(__file__).with_name("return.json").read_text(encoding="utf-8"))
    assert return_trial.collect() == row
    n = sum(row["triples"])
    assert n == 30720
    g, d = 1/sqrt(5), 3/5-2*sqrt(5)/25
    radius = sqrt(log(480)/(2*n))
    b, f, both = 0, 0, 0
    for (i, j, last), k in zip(TRIPLES, row["triples"], strict=True):
        negative = (1-g)/10 if i == j else 0
        total = (1+(i+j)*g+i*j*d)/4
        expected = negative if last < 0 else total-negative
        assert abs(k/n-expected) < radius
        b += k*(i != j)
        f += k*(last < 0)
        both += k*(i != j and last < 0)
    assert abs(b/n-(1-d)/2) < radius
    assert abs(f/n-(1-g)/5) < radius
    assert both == 0
    swapped = row["swapped"]/n
    target = (1-d)*(1-g)/10
    assert abs(swapped-target) < sqrt(2)*radius
    low = (b/n-radius)*(f/n-radius)
    high = (b/n+radius)*(f/n+radius)
    assert min(b/n, f/n) > radius
    assert 1-480**(-1/n) < .000201 < .02927 < low
    assert swapped-sqrt(2)*radius < high and swapped+sqrt(2)*radius > low


def test_actual_directions_give_the_predicted_eight_cells():
    # Compute the whole experiment by native comparisons alone on each reset.
    for p in network.ports:
        axis = network.frames.R[p][0]
        ring = network.frames.R[axis]
        assert dot(p, axis) == G
        table = defaultdict(Q)
        for s, z, t in TRIPLES:
            q = ring[(ring.index(p)+z-s) % 5]
            table[s, s*t, s*t*z] += (1+s*G)*(1+z*G)*(1+t*dot(p, q))/8
        for i, j in product(SIGNS, repeat=2):
            assert table[i, j, -1] == ((1-G)/10 if i == j else 0)
            mass = (1+(i+j)*G+i*j*rule.D)/4
            assert table[i, j, -1]+table[i, j, 1] == mass
            v = rule.after(0, i+j)
            assert table[i, j, -1] == mass*(1-v[0])/2


def test_response_involution_and_scalar():
    t, m, d = rule.T, rule.M, rule.D
    assert d == (3-2*G)/5 and d.a*d.a-5*d.b*d.b == Fraction(41, 125)
    for i, a in enumerate(PORTS):
        assert rule.inner(t[i], m) == m[i]
        for j, b in enumerate(PORTS):
            assert t[i][j] == t[j][i]
            assert rule.inner(t[i], rule.port(b)) == t[i][j]
            assert rule.inner(t[i], t[j]) == (1-d)*dot(a, b)+m[i]*m[j]
    for b in PORTS:
        v = rule.port(b)
        for sign in SIGNS:
            w = rule.update(v, sign)
            assert rule.inner(w, w) == 1
            assert rule.update(w, -sign) == v
            assert rule.inner(m, w) == rule.advance(rule.inner(m, v), sign)


def conjugate(x):
    return Q(x.a, -x.b)


def certify(x, budget):
    p = (1+x)/2
    table = compile_reply(p, limit=budget)
    assert min(table) >= 0 and max(table) <= 1
    assert sum(a*b for a, b in zip(table, counts(len(table)-1), strict=True)) == p


@pytest.mark.parametrize("b", PORTS)
def test_complete_count_and_tail(b):
    # The same rational box in coefficient space works for the entire tail.
    for sign in SIGNS:
        v = rule.port(b)
        for k in range(13):
            x = rule.inner(rule.M, v)
            certify(x, 2)
            for y in v:
                certify(y, 13)
            if k < 12:
                v = rule.update(v, sign)
        for z, d in ((x, rule.D), (conjugate(x), conjugate(rule.D))):
            assert 0 < sign*z and z*z < d < 1
            assert z*z > d*(1-Fraction(1, 2*250**2))**2
        for da, db in product(SIGNS, repeat=2):
            delta = Q(Fraction(da, 100), Fraction(db, 250))
            for y in v:
                certify(y+delta, 13)
            certify(x+delta, 2)


def test_need_both_budgets():
    rng = Random(313)
    assert rule.next_sign(0, -1, rng) in SIGNS
    assert rule.endpoint(11, -1, 1, rng) in SIGNS
    with pytest.raises(ValueError):
        compile_reply((1+rule.advance(G, -1))/2, limit=1)
    with pytest.raises(ValueError):
        compile_reply((1+rule.after(11, -1)[1])/2, limit=12)
