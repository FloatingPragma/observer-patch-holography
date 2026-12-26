"""What reaches the four-way response, and what cannot repeat it?"""

from collections import Counter
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import sympy as sp

from ..janus import network
from . import joint, joint_trial, menu
from .exact import Q, ROOT


def orientations(q):
    one, two = Counter(), Counter()
    for u in menu.AXES:
        one[network.pole(u, network.side(q, u))] += Q(1)/6
    for u, v in joint.PAIRS:
        cell = joint.candidates(network.pole(u, network.side(q, u)),
                                network.pole(v, network.side(q, v)))
        assert len(cell) == 2
        for w in cell:
            two[w] += Q(1)/30
    assert one[q] == Q(1)/6
    assert two[q] == Q(1)/3
    assert set(one) == set(two) == {q, *network.frames.R[q]}
    for w in one:
        prob = (1-joint.DOUBLE)*one[w]+joint.DOUBLE*two[w]
        assert prob == menu.dot(q, w)/menu.H
        yield w, prob


def test_native_frames():
    assert len(joint.frames()) == 5
    for turns in joint.frames():
        for q in network.ports:
            orbit = [t[q] for t in turns]
            assert len(set(orbit)) == 4
            assert set(orbit) == {network.opp[w] for w in orbit}
            assert all(t[t[q]] == q for t in turns)


def test_one_more_sign():
    # Enumerate complete tag probabilities in the switch and in the programmed control.
    for q in network.ports:
        m = joint.programmed(q)
        probes = tuple(orientations(q))
        for p in network.ports:
            counts = Counter()
            for w, prob in probes:
                opposite = tuple(t[w] for t in joint.TURNS)
                for v in opposite:
                    selected = v if network.side(p, v) < 0 else network.opp[v]
                    counts[opposite.index(selected)] += prob/4
            expected = [(1-menu.dot(p, t[q]))/4 for t in joint.TURNS]
            assert [counts[i] for i in range(4)] == expected
            assert sum(expected) == 1 and max(expected) <= Q(1)/2
            for i, out in enumerate(m.outlets):
                assert out.tag == (i, 1)
                total = Q()
                for k, u in enumerate(menu.AXES):
                    dist = m.plus[k] if network.side(p, u) == 1 else m.minus[k]
                    total += m.masses[k]*dist[i]
                assert total == expected[i]
                if p == i and q == joint.reset(i):
                    assert total == Q(1)/2


def test_one_sign_each():
    # A universal score bound and a sharper bound on the depolarized response family.
    h = menu.H
    for u, v in product(menu.AXES, repeat=2):
        aligned = [p for p in network.ports if network.side(p, u) == 1]
        assert len(aligned) == 6
        assert sum(menu.dot(p, v) for p in aligned) == h*menu.dot(u, v)
    assert h*h/36 < Q(1)/3
    s = sp.Matrix([[network.side(u, v) for v in menu.AXES] for u in menu.AXES])
    assert s.det() != 0
    assert (s-sp.eye(6))**2 == 5*sp.eye(6)

    # Signed sector coefficients at the maximal contrast h/6. Absolute values
    # supply the constant terms. Use all four alternatives on the same axis pair.
    coeff = {(u, v): tuple(-menu.dot(u, r[v])/(24*h) for r in joint.TURNS)
             for u, v in product(menu.AXES, repeat=2)}
    assert all(sum(c) == 0 for c in coeff.values())
    assert all(sum(abs(c[j]) for c in coeff.values()) == Q(1)/4 for j in range(4))
    for p, q in product(network.ports, repeat=2):
        for j, t in enumerate(joint.TURNS):
            prob = sum(abs(c[j])+network.side(p, u)*network.side(q, v)*c[j]
                       for (u, v), c in coeff.items())
            assert prob == (1-h*menu.dot(p, t[q])/6)/4


def test_spin_description():
    # Use the joint eigenframe of the three half turns, with one axis per turn.
    x = sp.Matrix([[0, 1], [1, 0]])
    y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    z = sp.diag(1, -1)
    correlations = [sp.kronecker_product(a, a) for a in (x, y, z)]
    effects = []
    for j in range(4):
        effect = sp.eye(4)
        for k, c in enumerate(correlations, 1):
            effect -= c if not j or j == k else -c
        effects.append(effect/4)
    assert sum(effects, sp.zeros(4)) == sp.eye(4)
    for i, a in enumerate(effects):
        assert a.rank() == 1
        for j, b in enumerate(effects):
            assert a*b == (a if i == j else sp.zeros(4))


def test_cycles():
    data = json.loads(Path(__file__).with_name("joint.json").read_text(encoding="utf-8"))
    assert len(data) == 4
    for i, row in enumerate(data):
        assert joint_trial.cycle(i//2, bool(i % 2)) == row
        a, b, d = row["score"]
        n = row["count"]
        low = (a+b*sqrt(5))/(n*d)-sqrt(2*log(320)/n)
        assert (low > (1+sqrt(5))**2/36) == (row["homes"] == 80)
