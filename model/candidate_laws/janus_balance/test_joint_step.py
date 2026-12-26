"""Compare every native joint setting with the spin calculation and the local bound."""

from itertools import product
from math import cos, pi, sin, sqrt

import numpy as np

from ..janus import network
from . import joint_step as step
from .exact import ROOT


def number(q):
    return float(q.a)+sqrt(5)*float(q.b)


def test_full_table():
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    y = 1j*x@z
    unit = np.eye(2)
    g = 1/sqrt(5)
    angle = 2*pi/5
    axes = {0: z}
    assert tuple(network.frames.R[0]) == step.PORTS[1:]
    for k, port in enumerate(network.frames.R[0]):
        axes[port] = g*(z+2*cos(angle*k)*x+2*sin(angle*k)*y)
    probe = (unit+axes[1])/2
    state = np.kron(probe, probe)
    change = cos(angle/2)*np.eye(4)-1j*sin(angle/2)*np.kron(z, z)
    for a, b in step.PAIRS:
        row = step.probabilities(a, b)
        assert min(row.values()) >= 0 and sum(row.values()) == 1
        for (i, j), p in row.items():
            joint = np.kron(unit+i*axes[a], unit+j*axes[b])/4
            direct = np.trace(state@change@joint@change.conj().T)
            assert abs(direct-number(p)) < 1e-13


def test_axial_extension():
    g = ROOT/5
    # Draw two ordinary axial replies and extend their table as favourably
    # as possible to the missing double rotation, without any later signal.
    joint = {(i, j): (1+i*g)*(1+j*g)/4 for i, j in product(step.SIGNS, repeat=2)}
    table = {}
    for (a, b), mass in joint.items():
        p = 1 if a == b == -1 else ((ROOT-1)/2 if b == -1 else 0)
        q = 1 if a == b == -1 else ((ROOT-1)/2 if a == -1 else 0)
        for i, left in ((-1, p), (1, 1-p)):
            for j, right in ((-1, q), (1, 1-q)):
                table[a, b, i, j] = mass*left*right
    for (x, y), (a, b) in zip(((0, 1), (0, 3), (2, 1)), ((0, 0), (0, 5), (5, 0)), strict=True):
        for result, p in step.probabilities(a, b).items():
            assert sum(v for t, v in table.items() if (t[x], t[y]) == result) == p
    best = sum(t[2]*t[3]*v for t, v in table.items())
    assert best == 7*step.G*step.G-2*g
    assert step.moments(5, 5)[2]-best == (12*g-4)/5


def test_all_assignments():
    score, cost = step.verify()
    assert score == 2+4*step.G/5 and cost == 2*step.G/5
    assert len({word for word, _, _ in step.LOCAL}) == len(step.LOCAL)
    for word in range(4096):
        def corr(a, b):
            i, j = step.response(word, a, b)
            return i*j
        assert abs(-corr(0, 7)+corr(0, 5)+corr(5, 7)+corr(5, 5)) == 2
