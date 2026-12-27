import json
from itertools import product
from math import isclose, pi, sin, sqrt
from pathlib import Path

import numpy as np
import pytest

from . import law, trial
from ..janus import network
from ..janus.split_reader.turn import dot
from .readout import classify


def test_native_probe_obstruction():
    # A sign disagreement on any native pole costs a positive repeat probability.
    # Check the best ratio over every signed pole and every oblique pair.
    ratios = []
    for p, v in product(law.PORTS, repeat=2):
        if abs(dot(p, v)) == 1:
            continue
        f = np.cross(law.V[v], law.V[p])/law.S
        for u in law.PORTS:
            ratios.append(2*abs(f@law.V[u])/(law.S*abs(dot(v, u))))
    assert isclose(max(ratios), 2*sqrt(5)*sin(2*pi/5))


def test_minimal_orbit_and_magnitudes():
    assert len(law.PAIRS) == 15
    gram = np.abs(law.V@law.U.T)
    for row in gram:
        np.testing.assert_allclose(np.sort(row), [0]*5+[law.A]*5+[sqrt(1-law.A**2)]*5,
                                   atol=1e-14)
    assert (np.sum(gram < 1e-8, axis=0) == 4).all()
    # Fix one axis. Exactly one other native axis shares each perpendicular probe.
    for i in law.AXES:
        zero = {j for j in range(15) if not law.SIGN[i][j]}
        for k in law.AXES:
            if k != i:
                assert len(zero & {j for j in range(15) if not law.SIGN[k][j]}) == 1


@pytest.mark.parametrize("hand", trial.HANDS)
def test_all_questions_and_pulses(hand):
    # Marginalize pole orientations and the fair tie coin, including conditional on verdict.
    for v in law.PORTS:
        for p in (None, *law.PORTS):
            prediction = law.V[v].copy()
            if p is not None and abs(dot(p, v)) < 1:
                prediction += hand*law.K*np.cross(law.V[v], law.V[p])/law.S
            for q in law.PORTS:
                total = np.zeros(2)
                for menu, mass in [(law.SMALL, (3-sqrt(5))/2), (law.LARGE, (sqrt(5)-1)/2)]:
                    for i, bits in product(menu[q], range(4)):
                        x, y = law.reports(v, q, (i, bits), hand, p)
                        assert x in (-1, 1) and y in (-1, 1)
                        if abs(dot(v, q)) == 1:
                            assert x*y == dot(v, q)
                        total[0] += x*y*mass/20
                        total[1] += x*mass/20
                assert abs(total[0] - law.V[q]@prediction) < 1e-13
                assert abs(total[1]) < 1e-13


def test_settlement_and_measurement():
    level, seed, hand = 0, 49600000, 1
    runs = [law.settle(level, seed, hand, i) for i in range(3)]
    assert len({network.digest(pages, balls) for pages, balls, _, _ in runs}) == 1
    assert len({tuple(sequence) for _, _, sequence, _ in runs}) == 3
    for triple in trial.independent((level, seed, hand, False))[2]:
        i, j, k, sign = classify(triple)
        if i == 0:
            continue
        p, v, r = (w*law.V[q] for q, w, _, _ in triple)
        direct = np.cross(v, p)@r/law.S
        test = dict(rows=[[i, j, k, sign, 1]], hand=hand)
        assert abs(trial.scores(test)[3][1]-direct) < 1e-12


def test_predeclared_releases():
    releases = Path(__file__).with_name("results.jsonl").read_text().splitlines()
    repeats = 0
    for line, (level, hand) in zip(releases, product(range(2), trial.HANDS), strict=True):
        data = json.loads(line)
        assert (data["level"], data["hand"], data["count"]) == (level, hand, 512)
        assert data["first"] == 49600000 + 10000*level + 1000*trial.HANDS.index(hand)
        assert sum(row[-1] for row in data["rows"]) == 512*20*4**level
        hits, n, width, measured, predicted = trial.scores(data)
        repeats += hits
        assert n and max(abs(x-y) for x, y in zip(measured, predicted, strict=True)) < width
        assert (abs(measured[1]) > width) == bool(hand)
        assert (measured[2]-width > 1/3) == bool(hand and level)
    assert repeats == 50993
