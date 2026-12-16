"""An unread Gaussian meter tests three electric responses without pulse order."""

from fractions import Fraction as F
from itertools import product
from math import exp, sqrt

import numpy as np
import pytest
from numpy.polynomial.hermite import hermgauss

from . import q_strip as s

Q, AB = (1, 0), (0, 1)
SUM, DIFF = (1, 1), (1, -1)


def covariance(g, first, *rows, sigma=3, kappa=18):
    # Two equal-weight nodes per independent random phase are exact through
    # degree two. Each quadrature node drives both seam ends coherently.
    baseline = s.next_record(g, first, [F()] * 3, kappa)
    samples = []
    for signs in product((-1, 1), repeat=len(rows)):
        phases = [
            F(sum(a * row[j] for a, row in zip(signs, rows, strict=True)), 2 * sigma)
            for j in range(2)
        ]
        out = s.next_record(g, first, [*phases, F()], kappa)
        samples.append([out[d] - baseline[d] for d in s.READS[:4]])
    assert all(sum(values) == 0 for values in zip(*samples, strict=True))
    return [
        [sum(t[i] * t[j] for t in samples) / len(samples) for j in range(4)]
        for i in range(4)
    ]


def test_pointers_and_held_middle():
    p, h, panel, ids = s.q.apparatus()
    assert p.faces["runs"]["level202-r3000"] == s.MANIFEST
    g = p.chart
    assert [g.index[d] for d in s.READS[:4]] == [12, 3, 1, 10]
    for idx in ids:
        e = s.q.sharp(h, panel, idx, False)
        first = s.q.fb.step(g, (e, [F()] * len(g.area)))
        a = covariance(g, first, Q)
        b = covariance(g, first, AB)
        # Independent electric readout on each link. One self-answer per
        # face fixes its magnitude, the covariance checks the relative signs.
        assert [a[0][0], a[1][1], b[2][2]] == [1, F(1, 4), 1]
        assert a[0][1] == b[1][2] == F(-1, 2)
        assert b[1][1] == a[1][1]
        assert a[2][2] == b[0][0] == 0
        assert covariance(g, first, Q, AB) == [
            [1, F(-1, 2), 0, 0],
            [F(-1, 2), F(1, 2), F(-1, 2), 0],
            [0, F(-1, 2), 1, 0],
            [0, 0, 0, 0],
        ]
        for setting, sign in ((SUM, 1), (DIFF, -1)):
            observed = covariance(g, first, setting)
            assert observed[1][1] == (1 + sign) / 2
            assert observed[0][2] == sign
            assert observed[3] == [0] * 4
            assert covariance(g, first, setting, sigma=6) == [
                [x / 4 for x in row] for row in observed
            ]
        for rows in ((Q,), (AB,), (Q, AB), (SUM,), (DIFF,)):
            # Halve the bracket but give the pointer a chirp of sqrt(3),
            # which doubles the width of its random electric phase.
            changed = covariance(g, first, *rows, kappa=9)
            assert covariance(g, first, *rows) == [
                [4 * x for x in row] for row in changed
            ]
        for setting, read in ((Q, 0), (AB, 2)):
            drive = [F(j, 6) for j in (*setting, 0)]
            answers = s.response(g, first, drive)
            assert answers[read] == 1 and answers[1] == F(-1, 2)
            assert answers == s.response(g, first, [2 * x for x in drive], 9)


def test_unread_kernel_and_extra_phase():
    # Integrate a real Gaussian amplitude and a chirped one against their
    # translates. The pointer histogram is independent of chirp.
    u, w = hermgauss(48)
    for sigma, d in product((3, 6), (1, 4, 7)):
        y = sqrt(2) * sigma * u
        for b in (0, sqrt(3)):
            amplitude = exp(-(d**2) / (8 * sigma**2))
            phase = np.exp(-1j * b * y * d / (2 * sigma**2))
            observed = amplitude * (w @ phase) / sqrt(np.pi)
            target = exp(-(1 + b * b) * d**2 / (8 * sigma**2))
            assert observed == pytest.approx(target, abs=2e-14, rel=0)


def test_resolution():
    # Tolerances are placed directly on variance differences, widths and
    # signed half-contrasts, not on the underlying shot counts.
    for v, low, high in ((1, 0.16652, 0.16681), (0.25, 0.33255, 0.33412)):
        lo = 1 / (2 * 3.001 * sqrt(v + 0.001))
        hi = 1 / (2 * 2.999 * sqrt(v - 0.001))
        assert low < lo < hi < high
        if v == 1:
            assert 0.16636 < lo * 0.999 < hi * 1.001 < 0.16698
