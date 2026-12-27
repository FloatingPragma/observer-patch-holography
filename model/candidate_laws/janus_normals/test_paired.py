from itertools import product
from math import cos, isclose, pi, sin, sqrt

import numpy as np
import pytest

from . import law, paired, trial


@pytest.mark.parametrize("hand", trial.HANDS)
def test_ordinary_or_paired_response(hand):
    # Check every admissible pair against two rotations, without fitting an angle.
    for i, j in product(law.PORTS, repeat=2):
        if j == law.network.opp[i]:
            continue
        p, v = law.V[i], law.V[j]
        parallel = (v@p)*p
        transverse = v-parallel
        target = np.zeros(3)
        for t in (1, -1):
            direction = (parallel + cos(pi/3)*transverse +
                         sin(t*pi/3)*np.cross(v, p))
            target += (.5+t*hand*paired.C/sqrt(3))*direction
        assert np.linalg.norm(target) <= 1+1e-14
        assert abs(target@p-v@p) < 1e-14
        assert abs(target@v-(1 if i == j else .6)) < 1e-14
        prior = i if i != j else None
        for q in law.PORTS:
            probabilities = np.zeros((2, 2))
            weights = abs(law.U@law.V[q])
            for pole in np.flatnonzero(weights > 1e-8):
                for bits in range(4):
                    x, y = law.reports(j, q, (pole, bits), hand, prior, paired=True)
                    probabilities[int(x > 0), int(y > 0)] += weights[pole]/(4*sum(weights))
            for x, y in product((-1, 1), repeat=2):
                predicted = (1+x*y*(law.V[q]@target))/4
                assert abs(probabilities[int(x > 0), int(y > 0)] - predicted) < 1e-14


def test_oblique_scores_and_held_out_classes():
    rows = list(paired.compare(paired.records()))
    assert len(rows) == 12
    flips = repeats = 0
    for level, h, group, result, train, test in rows:
        scores, widths = result["values"], result["widths"]
        for x, y, d in zip(scores, result["targets"], widths, strict=True):
            assert abs(x-y) < d
        assert (abs(scores[2]) > widths[2]) == bool(h)
        assert scores[4] > widths[4]
        assert (scores[3]+widths[3] < 1/3) == (bool(level) or not h)
        flips += result["flips"]
        repeats += result["repeats"]
        a, b = train
        x, y = test
        assert abs(a-x) <= b+y
        assert (abs(a+x) > b+y) == bool(h)
        assert (abs(x) > y) == bool(h)
    assert (flips, repeats) == (8522, 42857)


def test_paired_legal_orders_and_axis_sign():
    runs = [law.settle(0, 49700000, 1, order, paired=True) for order in range(3)]
    assert len({law.network.digest(pages, logs) for pages, logs, _, _ in runs}) == 1
    book = trial.independent((0, 49700000, 1, True))[2]
    totals = [[], []]
    for triple in book:
        p, v, r = (w*law.V[q] for q, w, _, _ in triple)
        if abs(p@v) > .9:
            continue
        totals[int(p@v < 0)].append(np.cross(v, p)@r/law.S)
    # Give the fraction a denominator with an explicit zero-transverse test case.
    for index, values in enumerate(totals):
        assert values
        items = [[*trial.classify(triple), 1] for triple in book]
        data = {"hand": 1, "rows": [*items, [2+2*index, 2+2*index, 0, 0, 1]]}
        measured = paired.scores(2+2*index, data)["values"][2]
        assert isclose(sum(values)/(len(values)+1), measured, abs_tol=1e-13)
