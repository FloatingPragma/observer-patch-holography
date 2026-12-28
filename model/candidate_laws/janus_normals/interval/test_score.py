"""Rebuild the stage probabilities and check the two collectors' frozen panels."""

from cmath import exp
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import sqrt

import numpy as np

from . import law as held, run, score
from .. import law, return_net
from ..rotor.word import Number


def atoms(u, q):
    # Units of 1/20, including both private sign bits.
    mass = defaultdict(lambda: Number(0))
    for poles, weight in [(law.SMALL[q], Number(2, -1)), (law.LARGE[q], Number(-1, 1))]:
        for pole in product(poles, range(4)):
            x, y = law.reports(u, q, pole, 1, None)
            mass[x == y, y > 0] += weight
    return mass


def test_stage_probabilities():
    assert score.EXACT == {1: (3, 1), -1: (4, 0)}
    for u in law.PORTS:
        b = next(i for i in law.PORTS if i != u and law.V[i] @ law.V[u] > 0)
        first, second = atoms(u, b), atoms(u, law.network.opp[b])
        for arm, (a, c) in score.EXACT.items():
            rates = []
            for stage in range(2):
                mass = defaultdict(lambda: Number(0))
                for ((x, l), p), ((y, r), q) in product(first.items(), second.items()):
                    grant = held.grants(x, y, l, r, stage, arm == 1)
                    assert (grant == "stop") == (x and y and not l and not r)
                    mass[grant] += p*q
                assert mass["stop"] == Number(20)  # 20 out of 400
                assert mass["latch"] == mass["turn"]
                rates.append(mass["turn"]/mass["stop"])
            # The geometric series at each stage contributes 1/(1+rate*t).
            assert rates[0]+rates[1] == Number(a)
            assert rates[0]*rates[1] == Number(c)


def test_probe_columns():
    for u, r, q in product(law.PORTS, repeat=3):
        a, b, c = score.coefficients(score.rate.contrast(u, r, q))
        p, v, t = law.V[[u, r, q]]
        assert abs(a - (p @ v)*(p @ t)) < 1e-12
        assert abs(a+b - v @ t) < 1e-12
        assert abs(c - np.cross(v, p) @ t) < 1e-12


def test_tail_certificate():
    # Taylor polynomial in BOUNDS.md, evaluated as two exact rationals.
    def series(x, y=0):
        a, b = F(1), F(0)
        for k in range(20, 0, -1):
            a, b = 1+(a*x-b*y)/k, (b*x+a*y)/k
        return a, b

    mesh = []
    for j in range(17):
        t = F(j, 4)
        c, s = series(-t*19098/100000, t*58779/100000)
        mesh.append((98-155*series(-t/4)[0]-35*series(-t)[0]+80*c-45*s)/100)
    assert max(mesh) == mesh[-1] < F(-77, 10000)
    assert F(1, 25)**19 < F(87, 1000)**25
    assert 1.55/16+.35+.92*abs(score.H)**2 < .8


def check_arm(train, test, arm):
    readings = score.calibration(train, arm)
    ab = score.EXACT[arm]
    zero, length = score.two_point(ab)
    assert 0 < zero < 1 and 0 < length < 4
    for (p, n), s in zip(readings, (1, .25), strict=True):
        exact = score.transform(ab, s)
        assert abs(p-exact) < score.Z/(2*sqrt(n))
        assert abs(zero+(1-zero)*exp(-s*length)-exact) < 1e-12
    difference, margin, _ = score.aligned(test, arm)
    assert difference > margin
    for tag, s in [(0, 0), (1, 1), (-1, .25)]:
        phase, (x, y, z) = score.projection(test, arm, tag)
        prediction, radius = score.forecast(readings, score.H+s)
        exact = score.transform(ab, score.H+s)
        assert abs(exact-prediction) <= radius
        assert abs((phase-exact).real) < score.Z*sqrt(x)
        assert abs((phase-exact).imag) < score.Z*sqrt(z)
        if not tag:
            rival = zero+(1-zero)*exp(-length*score.H)
            assert phase.real-rival.real > score.Z*sqrt(x)
            lower, error = score.tail(readings, phase, (x, y, z))
            assert lower > error


def test_panels():
    panels = run.records()
    assert run.PANELS == [(0, 61300000, 16384), (1, 61400000, 4096)]
    assert len(panels) == len({row["digest"] for row in panels}) == 4
    total = 0
    for level, first, n in run.PANELS:
        near = law.network.levels()[level][0].across.tolist()
        sources = [return_net.route(near, h) for h in range(len(near))]
        expected = [h if i is None else i for h, i in enumerate(sources)]
        train, test = panels[2*level:2*level+2]
        for i, panel in enumerate((train, test)):
            assert (panel["level"], panel["first"], panel["n"]) == (level, first+i*n, n)
            assert len(bytes.fromhex(panel["digest"])) == 32
            assert panel["sources"] == expected
            rows = panel["rows"]
            assert len({tuple(row[:-1]) for row in rows}) == len(rows)
            assert all(len(row) == 4+6*i and row[-1] > 0 for row in rows)
            assert all(abs(row[j]) == 1 for row in rows for j in (0, 1, -2, -3))
            trials = sum(row[-1] for row in rows)
            assert trials == n*len(near)
            assert 0 <= panel["caps"] <= 2*trials
            assert 2*trials+panel["caps"]*(held.CAP-1) <= panel["polls"] <= 2*held.CAP*trials
            total += trials
        assert score.switch_score(test["rows"]) > score.Z
        for arm in (1, -1):
            check_arm(train["rows"], test["rows"], arm)
    assert .0099+2*total*(19/20)**held.CAP < .01
