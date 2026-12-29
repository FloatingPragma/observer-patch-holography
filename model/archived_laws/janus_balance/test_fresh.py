"""Audit the fixed-boost certificate and the withheld face comparison."""

from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from pytest import approx

from ..janus import network
from . import cone, fresh, return_rule as rule
from .exact import Q
from .menu import dot
from .steering_prediction import G


def test_replay():
    assert fresh.collect() == data()


def data():
    return json.loads(Path(__file__).with_name("fresh.json").read_text(encoding="utf-8"))


def estimate(counts, expected):
    n = sum(counts)
    mean = (counts[1]-counts[0])/n
    width = sqrt(2*log(440)/n)
    assert abs(mean-expected) <= width
    return mean-width, mean+width


def face(counts):
    return [sum(col) for col in zip(*counts[:3], strict=True)]


def test_registered_means():
    row = data()
    assert row["axes"][:3] == [0, 1, 5]
    assert sum(row["total"]) == 61440
    g, d = 1/sqrt(5), 3/5-2*sqrt(5)/25
    d1, d2 = estimate(row["total"], d)
    p1, p2 = estimate(row["positive"], .6)
    assert .39 < d1 < d2 < .45 and .57 < p1 < p2 < .624
    bound = (1+2*g)/3
    for k, (ordinary, control) in zip((-2, 0, 2), row["groups"], strict=True):
        assert len(ordinary) == len(control) == 6
        assert sum(map(sum, ordinary)) == sum(map(sum, control))
        expected = 1-4*(1-g)/(5*(1+k*g+d)) if k else 1
        axial = estimate(ordinary[0], expected)
        face_band = estimate(face(ordinary), bound*expected)
        estimate(face(control), bound)
        if k == 2:
            assert axial[0] < real(rule.after(0, k)[0]) < axial[1]
            assert face_band[1] < .548 < bound < .632 < real(forecast())
    assert sum(sum(map(sum, group[0])) for group in row["groups"]) == 61440


def real(v):
    a, b, den = v.coefficients()
    if a*b < 0:
        return (a*a-5*b*b)/(den*(a-sqrt(5)*b))
    return (a+sqrt(5)*b)/den


def forecast():
    state = rule.after(0, 2)
    return sum(rule.inner(state, rule.port(a)) for a in fresh.FACE)/3


def test_whole_native_hull_and_frames():
    scores = [sum(dot(b, a) for a in fresh.FACE)/3 for b in network.ports]
    assert max(scores) == (1+2*G)/3
    assert {i for i, x in enumerate(scores) if x == max(scores)} == set(fresh.FACE)
    assert forecast()-max(scores) == G/3
    for p, q in product(network.ports, repeat=2):
        rot = fresh.frame(p)
        assert rot[0] == p and dot(p, rot[q]) == dot(0, q)
        assert all(rot[network.opp[a]] == network.opp[rot[a]] for a in fresh.AXES)


def test_lift_on_the_whole_basis():
    for s, b in product((-1, 1), rule.PORTS):
        v = rule.port(b)
        m = tuple(s*x for x in rule.M)
        t, w = cone.boost(Q(1), v, m)
        assert t > 0 and rule.inner(w, w) == t*t
        assert w == tuple(t*x for x in rule.after(b, 2*s))
        assert cone.boost(t, w, tuple(-x for x in m)) == (1, v)


def test_trace_by_spatial_action():
    # Build the boosts entirely from signed turns in the three-dimensional span.
    # Their commutator fixes the normal, and its remaining trace is 4t^2 - 1.
    ring = network.frames.R[5]
    rot, = (r for r in network.frames.turns if r[5] == 5 and r[ring[0]] == ring[2])
    m = rule.M
    n = tuple(rule.inner(m, rule.port(rot[b])) for b in rule.PORTS)
    assert rule.inner(n, n) == rule.D

    def commutator(time, vector):
        for axis, sign in ((n, -1), (m, -1), (n, 1), (m, 1)):
            time, vector = cone.boost(time, vector, tuple(sign*x for x in axis))
        return time, vector

    trace, _ = commutator(Q(1), (Q(),)*6)
    for i, b in enumerate(rule.PORTS):
        _, w = commutator(Q(), rule.port(b))
        trace += w[i]/2
    t, square = cone.witness()
    assert trace == 4*t*t
    assert 0 < square < Q(1)/25
    assert cone.certificate() == (63, 324, 21)


def test_independent_spin_lift():
    # Use a real plane of symmetric 2 by 2 matrices to check the unsquared trace.
    d = real(rule.D)
    theta = 4*np.pi/5
    c = (.6**2+(d-.6**2)*np.cos(theta))/d
    x = np.diag([1., -1.])
    y = np.array([[0., 1.], [1., 0.]])
    a, b = [(np.eye(2)+np.sqrt(d)*v)/np.sqrt(1-d)
            for v in (x, c*x+np.sqrt(1-c*c)*y)]
    comm = a @ b @ np.linalg.inv(b @ a)
    t, square = cone.witness()
    assert np.trace(comm)/2 == approx(real(t), abs=1e-12)
    k = np.linalg.matrix_power(comm, 3)
    factor = 4-np.trace(k)**2+np.trace(k @ a @ np.linalg.inv(a @ k))-2
    assert factor == approx(real(square), abs=1e-10)
