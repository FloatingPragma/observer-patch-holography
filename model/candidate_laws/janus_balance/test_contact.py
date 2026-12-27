"""What joint clock does a recorded exchange permit?"""

from collections import Counter
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import pytest
from flint import arb, ctx

from ..janus import network
from . import contact, contact_trial, joint, menu, pair
from .exact import Q, ROOT


G = ROOT/5
SIGNS = (-1, 1)


def reference(arm):
    return {"shared": G*G, "muted": G*G, "single": G, "split": Q()}[arm]


def acceptance():
    # The independent turn/tag enumeration is in test_pair.test_opening_symmetry.
    result = Counter()
    for axes, mass in (([(u,) for u in menu.AXES], 1-joint.DOUBLE), (joint.PAIRS, joint.DOUBLE)):
        for chosen in axes:
            for bit in SIGNS:
                a, b = pair.directions(bit, chosen, False)
                result[1 if a == 4 else -1, 1 if b == 1 else -1] += mass/(2*len(axes))
    for (bit, sign), mass in result.items():
        assert mass == (1+G*sign)/4
    return result


@pytest.mark.parametrize("arm", contact.ARMS)
def test_conditional_pair(arm):
    hidden = acceptance()
    draws = list(product(SIGNS, repeat=2)) if arm == "split" else [(m, m) for m in SIGNS]
    joint_mass = Counter()
    for x, y in draws:
        for (i, a), (j, b) in product(hidden, repeat=2):
            u = i if arm == "single" else i*a
            joint_mass[x*i, y*j, u, j*b] += hidden[i, a]*hidden[j, b]/len(draws)
    for x, y, u, v in product(SIGNS, repeat=4):
        assert joint_mass[x, y, u, v] == (1+x*y*u*v*reference(arm))/16
        assert joint_mass[x, y, u, v] > 0
    for p, q in product(network.ports, repeat=2):
        expected = reference(arm)*menu.dot(0, p)*menu.dot(0, q)
        assert sum(m*x*y*menu.dot(network.pole(0, u), p)*menu.dot(network.pole(0, v), q)
                   for (x, y, u, v), m in joint_mass.items()) == expected


def test_native_turns():
    ring = contact.RING
    turn, = (r for r in network.frames.turns if r[0] == 0 and r[1] == ring[1])
    assert ring == (1, 7, 10, 11, 5)
    assert tuple(turn[i] for i in ring) == ring[1:]+ring[:1]
    for k, mean, effect in ((0, -G, Q()), (1, Q(), G), (2, (1+G)/2, (1-G)/2)):
        for s in SIGNS:
            scores = [Q(), Q(), Q()]
            for sigma, tau, beta in product(SIGNS, repeat=3):
                u = network.pole(ring[2], sigma)
                mass = (1+beta*menu.dot(network.pole(1, tau), 0))/8
                contrast = menu.dot(u, ring[(k*s*beta) % 5])
                for i, factor in enumerate((sigma, sigma*s*beta, sigma*s*tau)):
                    scores[i] += mass*factor*contrast
            assert scores == [mean, effect, G*effect]
    assert (1+G)/(1-G) == (3+ROOT)/2
    assert (1+G*G)/(1-G*G) == Q(3)/2


def test_joint_generator():
    # Independent four-dimensional matrix check. No matrices enter the service.
    z = np.diag([1., -1.])
    eye = np.eye(2)

    def spin(i):
        theta = 2*np.pi*i/5
        a = 1/sqrt(5)
        b = 2*a*np.exp(1j*theta)
        return np.array([[a, b.conjugate()], [b, -a]])

    for s, r in product(SIGNS, (.2, 1/sqrt(5))):
        rho = (np.eye(4)+s*r*np.kron(z, z))/4
        gap = log((1+r)/(1-r))
        for k in range(-2, 3):
            t = k*(2*np.pi/5)/gap
            flow = np.diag(np.exp(-1j*t*np.log(np.diag(rho))))
            expected = sum(np.kron(spin(k*s*beta), (eye+beta*z)/2) for beta in SIGNS)
            moved = flow @ np.kron(spin(0), eye) @ flow.conj().T
            assert np.max(np.abs(moved-expected)) < 1e-13


def limits(cell):
    minus, plus = cell
    radius = sqrt(2*log(7680)/(minus+plus))
    mean = (plus-minus)/(minus+plus)
    return mean-radius, mean+radius


def test_common_step_from_signs():
    # Post-analysis on the simultaneous intervals, no exact bias supplied.
    rows = json.loads(Path(__file__).with_name("contact.json").read_text(encoding="utf-8"))
    for arm, low, high in (("shared", .13, .27), ("single", .37, .50)):
        row, = (r for r in rows if r["homes"] == 80 and r["arm"] == arm)
        cells = [row[name] for name in ("minus", "plus")]
        biases = [limits(z[2]) for z in cells]
        assert low < max(x for x, _ in biases) < min(y for _, y in biases) < high
        means = [limits(z[i]) for z in cells for i in (3, 6)]
        assert -.07 < max(x for x, _ in means) < min(y for _, y in means) < .06
        assert all(limits(z[i])[0] > 0 for z in cells for i in (4, 7))
    with ctx.workprec(128):
        scale = -4*(4*arb.pi()/5).cos()/5
        assert (arb(27)/100/scale).acos() > arb(113)/100
        assert (arb(14)/100/scale).acos() < arb(136)/100
        assert (arb(37)/100).atanh()/(arb(27)/100).atanh() > arb(140)/100
        assert (arb(50)/100).atanh()/(arb(13)/100).atanh() < arb(421)/100
        assert 113*140 > 136*100 and 136*421 < 20000*arb.pi()


@pytest.mark.parametrize("level,arm", product((0, 1), contact.ARMS))
def test_release(level, arm):
    rows = json.loads(Path(__file__).with_name("contact.json").read_text(encoding="utf-8"))
    row = rows[4*level + contact.ARMS.index(arm)]
    assert row == contact_trial.collect(level, arm)
    assert sum(sum(row[name][0]) for name in ("minus", "plus")) == row["homes"]*row["size"]//2
    g = 1/sqrt(5)
    for name in ("minus", "plus"):
        cells = row[name]
        assert len(cells) == 9+6*level
        assert len(set(map(sum, cells))) == 1
        ref = reference(arm)
        expected = [0, 0, float(ref.a)+sqrt(5)*float(ref.b)]
        for t in range(3, len(cells), 3):
            if arm == "muted":
                mean, effect = -g, 0
            elif t < 9:
                mean, effect = 0, g
            else:
                mean, effect = (1+g)/2, (1-g)/2
            expected.extend((mean, effect, g*effect))
            if level:
                e, w = map(limits, cells[t+1:t+3])
                if arm == "muted":
                    assert e[0]-g*w[1] < 0 < e[1]-g*w[0]
                else:
                    assert e[0]-g*w[1] > 0
        for cell, target in zip(cells, expected, strict=True):
            low, high = limits(cell)
            assert low < target < high
