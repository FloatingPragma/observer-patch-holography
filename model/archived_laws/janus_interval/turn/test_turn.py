"""Audit the rotation, qubit convention, independent information and full records."""

import json
from itertools import product
from math import cos, log, pi, sqrt

import sympy as sp

from ...janus import network
from ...janus_carry.trial import neighbours
from .. import search
from ..test_interval import response
from . import reading, rule, trial


def test_native_rotation():
    group = network.frames.turns
    for a in range(12):
        turn = tuple(rule.turn(a, p, 1) for p in range(12))
        assert turn in group
        assert {tuple(rule.turn(a, p, m) for p in range(12)) for m in range(5)} == {
            tuple(g) for g in group if g[a] == a
        }
        for g in group:
            assert all(g[turn[p]] == rule.turn(g[a], g[p], 1) for p in range(12))
        for p in range(12):
            assert rule.turn(a, p, 5) == p
            assert rule.turn(network.opp[a], p, 1) == rule.turn(a, p, -1)


def test_reference_and_detector():
    # Compute conditional directions directly from the native comparison probabilities.
    kernel = (sp.eye(12)/6 + 5*response(False)/6).expand()
    dot = (12*kernel-sp.ones(12)).expand()
    expected = [1, (sp.sqrt(5)-1)/4, -(sp.sqrt(5)+1)/4]
    for a in range(12):
        assert sp.expand((kernel*dot)[a, a]) == sp.Rational(1, 3)
        for m in range(4):
            step = [rule.turn(a, p, m) for p in range(12)]
            assert all(kernel[a, step[p]] == kernel[a, p] for p in range(12))
            for shift in range(2):
                v = [rule.turn(a, p, shift) for p in range(12)]
                # For a uniform terminal question the mean signed direction is input / 3.
                mean = sum(kernel[a, p]*dot[step[p], v[p]]/3 for p in range(12))
                distance = min(abs(m-shift), 5-abs(m-shift))
                assert sp.expand(mean - (1+2*expected[distance])/9) == 0
    assert (kernel*dot).expand() == dot/3
    assert (kernel*dot.applyfunc(lambda x: x**2)).expand() == sp.ones(12)/3


def test_four_sign_encodings():
    for target in product((-1, 1), repeat=3):
        encodings = {}
        for raw in product((-1, 1), repeat=3):
            word = tuple(target[j]*raw[j]*raw[(j+1) % 3] for j in range(3))
            encodings[word] = encodings.get(word, 0)+1
        assert len(encodings) == 4 and set(encodings.values()) == {2}
        assert all(a*b*c == target[0]*target[1]*target[2] for a, b, c in encodings)


def test_gauge_and_order():
    near = neighbours(1)
    rows = search.responses(near, 1)[0]
    for x in (0, 1, 1234567):
        k = sum(((v & x).bit_count() % 2) << i for i, v in enumerate(rows))
        candidates = reading.lifts(near, k)
        assert len(set(candidates)) == len(candidates) == 2048
        assert all(not c & 1 and all((v & c).bit_count() % 2 == (k >> i & 1)
                                   for i, v in enumerate(rows)) for c in candidates)
    original = rule.settle(0, 14882000, order=0)
    assert all(rule.settle(0, 14882000, order=i) == original for i in (1, 2))


def test_agreement():
    results = trial.collect()
    assert results == json.loads(trial.RECORD.read_text(encoding="utf-8"))
    assert results["count"] == 192
    for h in (40, 48):
        for label in ("empty", "mark", "parity", "still"):
            assert results["arms"]["possible"][f"{label}_{h}"] == [2 if label == "mark" else 0]
    for panel in results["panels"]:
        assert panel["exact"] == [1, 1]
        assert all(s[0] > 1 and s[2:] == [1, 1] for s in panel["sizes"])
    stats = results["stats"]
    assert stats["events"] == stats["joint"] == 16896 and not stats["incompatible"]
    assert stats["joint_parity"] > 0 and stats["joint_still"] > 0
    for key, tally in results["moments"].items():
        n = sum(tally.values())
        mean = (tally.get("same", 0) - tally.get("opposite", 0)
                + (tally["acute"] - tally["obtuse"])/sqrt(5))/n
        if key == "incoming":
            target = 1/3
        else:
            m, column = map(int, key.split("_"))
            target = 1/9 if not column else (1 + 2*cos((m-column+1)*2*pi/5))/9
        assert abs(mean-target) <= sqrt(2*log(520)/n)
