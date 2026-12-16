"""Check both response columns per contact, independently of the exchange odds."""

from collections import defaultdict
from fractions import Fraction as F
from math import pi

import numpy as np
from numpy.polynomial.hermite_e import hermegauss

from . import q_strip as s

Q, M, BK, REF = 12, 3, 1, 10
fb = s.q.fb


def meter(g):
    parents = {Q: M, BK: M, M: REF}
    for i in (Q, BK):
        for a, b in g.boundary[i]:
            parents.setdefault(g.index[b, a], i)
    assert len(parents) == 12 and REF not in parents
    weights = defaultdict(int)
    for i in parents:
        j = i
        while j != REF:
            k = parents[j]
            dart = min(d for d in g.boundary[j] if g.index[d[::-1]] == k)
            weights[dart] += g.area[i]
            j = k
    assert len(weights) == 12 and sum(weights.values()) == 48
    return weights


def total(weights, e):
    return sum(w * e[d] for d, w in weights.items())


def correct(g, e, edge):
    a, _ = edge
    # Outgoing Gauss sum equals the change of charge at the first holder.
    charge = sum(e[a, b] for b in g.rows[a] if b > 0)
    out = e.copy()
    fb.add(out, edge, -charge)
    return out, charge


def test_split_response_columns():
    g = s.q.apparatus()[0].chart
    weights = meter(g)
    # Independent unit coefficients for the final and integrated current.
    # For a unit residence the shear contributes -K e_s, i.e. subtract
    # the electric input from a free step with zero magnetic input.
    for i in (Q, BK):
        for edge in g.boundary[i]:
            direct = defaultdict(F)
            fb.add(direct, edge, F(1))
            dwell, _ = fb.step(g, (direct, [F()] * len(g.area)))
            fb.add(dwell, edge, -1)
            for field, expected in ((direct, 1), (dwell, 0)):
                out, charge = correct(g, field, edge)
                assert charge == expected
                assert total(weights, out) == 0
                if edge[::-1] == s.PULSES[1]:
                    assert total(weights, field) == 7 * expected
                    assert out[s.READS[0]] == 0


def test_ab_control_on_sharp_words():
    p, h, panel, ids = s.q.apparatus()
    assert p.faces["runs"]["level202-r3000"] == s.MANIFEST
    g = p.chart
    weights = meter(g)
    ab = h["A"], h["B"]
    assert ab == s.PULSES[1] and weights[ab[::-1]] == 7
    # AB is directed out of M. The opposed impulse shifts it by +1.
    for word, idx, numerator in zip(s.q.NAMES, ids, (-161, -77, 239, 323), strict=True):
        e = s.q.sharp(h, panel, idx, False)
        first = fb.step(g, (e, [F()] * len(g.area)))
        j = 4 if "A" in word else -4
        for sign in (-1, 1):
            z = first[1].copy()
            z[Q] += sign
            z[BK] -= sign
            lag_one = fb.step(g, (first[0], z))
            assert lag_one[0][ab] == F(numerator, 162) + sign
            # Both sine factors in the signed hop formula stay in their
            # monotone intervals for |Z| <= 2.
            d = F(j, 108) * (F(numerator, 162) + F(j, 2))
            assert 0 < 2 * d < F(1, 8)
            free, _ = fb.step(g, lag_one)
            blank, _ = fb.step(g, fb.step(g, first))
            assert total(weights, free) == total(weights, blank)


def test_unsubtracted_detector_on_displaced_gaussians():
    # Direct detuning integral, independent of the sphere representation.
    for nodes in (16, 48):
        x, weights = hermegauss(nodes)
        weights /= np.sqrt(2 * pi)
        for width, target in (
            (3, 0.00684318944),
            (6, 0.00663852502),
            (30, 0.00291592765),
        ):
            raw = []
            for numerator in (-161, -77):
                field = numerator / 162 + width * x
                rate = []
                for sign in (1, -1):
                    omega = np.hypot(pi / 4, (field + 2 + sign) / 27)
                    rate.append(weights @ ((pi / 4) * np.sinc(omega / pi)) ** 2)
                # The edge in the detector is B→A, opposite to A's charge change.
                raw.append(-7 * 4 * (rate[0] - rate[1]) / 2)
            assert raw[1] > raw[0] > 0
            assert abs(raw[1] - raw[0] - target) < 1e-10
