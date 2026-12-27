import json
from math import isclose, pi, sqrt

from . import read, witness
from ... import law, network
from ..turn import dot


def test_native_responses_and_transverse_readout():
    # Integrate the native poles directly, with no transition formula in the weights.
    Z = 2+2*sqrt(5)
    ports = range(12)
    kernel = [[0.]*12 for _ in ports]
    for v in ports:
        for q in ports:
            for u in ports:
                x, y = law.reports(v, q, u)
                r = network.pole(q, law.compare(x, y))
                kernel[v][r] += abs(dot(q, u))/(12*Z)
        for r in ports:
            assert isclose(kernel[v][r], (1+dot(v, r))/12, abs_tol=1e-14)
    for p in ports:
        for group, mean in enumerate(read.BIAS):
            weights = [(v, prob) for v, prob in enumerate(kernel[p])
                       if prob and (dot(p, v) < 0) == bool(group)]
            for q in ports:
                prediction = sum(prob*dot(v, q) for v, prob in weights)/sum(b for _, b in weights)
                assert isclose(prediction, mean*dot(p, q), abs_tol=1e-14)
            for v, _ in weights:
                x = y = longitudinal = 0.
                for r, prob in enumerate(kernel[v]):
                    item = read.classify([(a, 1, 1, 1) for a in (p, v, r)])
                    scores = dict(read.scores(*item))
                    longitudinal += prob*scores["reset"]
                    a, b = scores.get("horizontal", 0), scores.get("vertical", 0)
                    assert a*a+b*b <= 1+1e-14
                    x += prob*a
                    y += prob*b
                assert isclose(longitudinal, dot(p, v)/3, abs_tol=1e-14)
                if v != p:
                    assert isclose(x, 1/3, abs_tol=1e-14) and abs(y) < 1e-14


def test_two_gaps_and_phase_bound():
    a, b = witness.A, witness.B
    assert 1.2859 < a < 1.2860 and .9624 < b < .9625
    assert a*a+b*b < 2.581
    for m in range(5):
        for n in range(4):
            if (m, n) not in ((0, 0), (4, 3)):
                assert abs(m*b-n*a) > .315
    assert (2*pi*.315)**2/2.581 > 1.5
    assert (8*pi-18*a)**2 > 1.5


def test_released_predictions():
    first = json.loads((read.HERE/"results.json").read_text())
    second = json.loads((read.HERE/"repeat.json").read_text())
    for data, seed, n in [(first, 49500000, 2048), (second, 49510000, 4096)]:
        assert data["first"] == seed and data["count"] == n
        assert sum(row[-1] for row in data["rows"]) == 80*n
    checks = list(read.report(first))
    assert len(checks) == 12
    for group, key, n, measured, width, expected in checks:
        assert n and abs(measured-expected) < width
        if key == "reset":
            assert abs(measured-read.BIAS[group]) > width
        if key in ("parallel", "oblique"):
            assert abs(measured) > width
            pooled = (1 if key == "parallel" else read.G)/3
            assert abs(measured-pooled) > width
    limits = list(witness.limits(second))
    assert all(0 < alias < limit for _, limit, _, alias in limits)
    assert [row[0] for row in limits] == [33315, 12641]
    assert sum(row[1] for row in limits)*32/21 < .00154
