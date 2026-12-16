"""Direct front populations, local sign response and independent angle checks."""

import json
from math import cos, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import free_pair_gap as pair, neutral_width as width


def test_width():
    now = width.report()
    assert now == json.loads(width.OUT.read_bytes())
    assert now["manifest"] != now["pair_manifest"]
    for m, side, escape, loss, sigma, tail in (
        (1, "N", 0.435, 0.466, 0.751, 0.083),
        (2, "P", 0.465, 0.486, 0.772, 0.091),
    ):
        d = now[side]
        assert d["outer_min"] > escape
        assert d["loss_min"] > loss
        assert cos(sigma) ** 2 > 1 - d["loss_min"]
        # Even optimal phases inside and outside the tested arc cannot fit.
        assert (1 - tail) * cos(7 * 0.068) - tail > d["overlap_max"]
        assert width.bounds(0, m)["loss_min"] > d["loss_min"]
        assert d["single_line_tail_min"] > (0.134 if m == 1 else 0.141)


def test_direct_two_line_front():
    # Retain both upper and vacancy and the five coherent colour amplitudes.
    for m, side, path, reference in (
        (1, "N", pair.N_PHASE, 0.43731555),
        (2, "P", pair.P_PHASE, 0.46794996),
    ):
        data, v = pair.lines(side, json.loads(path.read_bytes()))
        g, _ = pair.t.f.panel(side)
        a = v.reshape(-1, 2)
        for links in pair.t.f.LAYERS[:2]:
            a = g.layer(links) @ a
        front = data[0][:, 0]
        pop = {}
        flow = np.zeros((2, 2), complex)
        for label in (0, 1, 4, 5):
            block = a.reshape(-1, 5, 2)[front == label].reshape(-1, 2)
            pop[label] = block.conj().T @ block
            if label:
                s = Sector([(445, 446)], {445: 0, 446: label}, [-3 * (m - 1)])
                hop = expm(-1j * s._generator([0]))[1, 0]
                flow += abs(hop) ** 2 * pop[label]
        np.testing.assert_allclose(sum(pop.values()), np.eye(2), atol=1e-10)
        np.testing.assert_allclose(pop[4], m * pop[0], atol=1e-12, rtol=0)
        assert abs(np.linalg.eigvalsh(flow)[0] - reference) < 1e-7
        data = width.report()[side]
        assert np.linalg.eigvalsh(flow)[0] > data["outer_min"]
        predicted_loss = flow + pop[4] / (2 * (m + 1))
        assert np.linalg.eigvalsh(predicted_loss)[0] > data["loss_min"]


def test_conditional_odd_and_hidden_phase():
    # Two outer vacancies, m U in m+1 core seats. A core turn lies
    # between C3 and B9. Its effect on the symmetric weight is zero.
    for m in (1, 2):
        labels = dict.fromkeys(range(m + 3), 4)
        labels.update({0: 0, 1: 0, 2: 0})
        edges = [(i, i + 1) for i in range(m + 2)]
        s = Sector(edges, labels, [-3 * (m - 1)] * len(edges))
        core = [j for j, w in enumerate(s.words) if w[:2] == (0, 0)]
        assert len(core) == m + 1
        for angle in (0, pi):
            v = np.zeros(len(s.words), complex)
            v[core] = 1 / sqrt(m + 1)
            v[s.words.index(tuple(labels.values()))] *= np.exp(1j * angle)
            for link in (1, 2, 0):
                v = expm(-1j * s._generator([link])) @ v
            p = sum(abs(z) ** 2 for z, w in zip(v, s.words, strict=True) if w[0] == 4)
            odd = sum(abs(x - y) ** 2 for x in v[core] for y in v[core]) / (
                2 * m * (m + 1)
            )
            assert abs(p - m / (4 * (m + 1))) < 1e-12
            assert abs(1 - np.linalg.norm(v[core]) ** 2 - 2 * p) < 1e-12
            ideal = 2 * p / (m * (m + 1))
            if angle == 0:
                assert abs(odd - ideal) < 1e-12
            else:
                assert abs(odd - 5 * ideal) < 1e-12
