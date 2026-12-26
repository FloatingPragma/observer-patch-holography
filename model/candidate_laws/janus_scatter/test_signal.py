"""Audit the vote change, response bound, mask and all predeclared decisions."""

from hashlib import sha256
from itertools import product
import json
from math import fsum, log, prod, sqrt

import pytest

from ..janus_turn.reader import dot, ETA, MAJORITY
from . import law, reader, trial


SIGNS = (-1, 1)
PORTS = range(12)


def test_ties_and_majority():
    # Integrate each tie pattern, then average the resulting majority
    # directly over all allowed signs, without the majority polynomial.
    weight = {-1: (5/9-ETA)/2, 0: 4/9, 1: (5/9+ETA)/2}
    for parity in SIGNS:
        values = []
        for orientations in product(weight, repeat=3):
            mass = prod(weight[o] for o in orientations)
            for signs in product(SIGNS, repeat=3):
                if prod(signs) != parity:
                    continue
                votes = [o or b for o, b in zip(orientations, signs, strict=True)]
                values.append(mass * (1 if sum(votes) > 0 else -1)/4)
        assert fsum(values) == pytest.approx(MAJORITY-reader.BIAS*parity, abs=1e-14)


def test_three_direction_detector():
    rho = (2+sqrt(5))/36
    values = []
    for p, q in product(PORTS, repeat=2):
        deflection = 1-dot(p, q)
        scores = [dot(p, a)-dot(q, a)-MAJORITY*deflection/3 for a in PORTS]
        values.extend(scores)
        for u in SIGNS:
            m = MAJORITY-reader.BIAS*u
            mean = fsum(scores[a] * (1 + dot(a, s)) * prob / 12
                        for s, prob in ((p, (1+m)/2), (q, (1-m)/2)) for a in PORTS)
            assert abs(mean + reader.BIAS*u*deflection/3) < 1e-14
    assert max(values)-min(values) == pytest.approx(4)
    assert reader.BIAS*(1-rho*rho)/6 > 0.00721
    assert 3*(1+sqrt(5))/2*rho**9 < 2.1e-8


def test_two_circuits_and_forecast():
    results = json.loads((trial.HERE / "results.json").read_text())
    for mark, row in zip((-1, 0, 1), results["controls"], strict=True):
        assert row["mark"] == mark
        data = law.turn.record(1, law.settle(1, 32, mark=mark, order=2))
        assert sha256(trial.canonical(data)).hexdigest() == row["digest"]
        arrivals = []
        for r, opening, incoming, _ in reader.audit(data, "scatter"):
            if r == 1:
                prediction = reader.forecast(opening, reader.wiring(data["near"]), 11, False)
            if r == 10:
                assert prediction == list(map(prod, incoming))
                assert prediction[0] == (-1 if mark == 0 else 1)
            locations = [[h, k] for h, bits in enumerate(incoming)
                         for k, s in enumerate(bits) if s < 0]
            assert locations == row["path"][r-1]
            assert len(locations) == int(mark != -1)
            if locations and locations[0][0] == 0:
                arrivals.append(r)
        assert arrivals == {-1: [], 0: [5, 10], 1: [6, 12]}[mark]


@pytest.mark.parametrize("rule", reader.RULES)
def test_only_opening_and_final_directions_enter_scores(rule):
    data = law.turn.record(0, law.settle(0, 27, rule))
    original = list(reader.final_scores(data))
    for book in data["books"]:
        for r, entry in enumerate(book):
            entry[2] = None  # No forwarded copies.
            if r not in (0, 5, 6):
                book[r] = None
                continue
            if r == 0:
                continue
            for word in [entry[0], *entry[1]]:
                if word:
                    for i in range(1, len(word)):
                        word[i] ^= 3  # Reverse both signs, keep every verdict.
    assert list(reader.final_scores(data)) == original


def test_reject_a_consistent_route_substitution():
    data = law.turn.record(0, law.settle(0, 27))
    data["books"][0][3][0][0] *= -1
    for j in data["near"][0]:
        data["books"][j][4][1][data["near"][j].index(0)][0] *= -1
    reader.turn.validate(data, 0)
    with pytest.raises(ValueError, match="Wrong route"):
        list(reader.audit(data, "scatter"))


def test_released_decisions():
    results = json.loads((trial.HERE / "results.json").read_text())
    specs = [(*s, rule) for s in trial.SERIES for rule in reader.RULES]
    for row, spec in zip(results["runs"], specs, strict=True):
        assert tuple(row[k] for k in ("level", "first", "count", "rule")) == spec
        level, _, n, rule = spec
        assert row["trials"] == (7, 31)[level]*n
        assert (row["inverse_errors"] == 0) == (rule != "free")
        assert sum(entry[2] for entry in row["returns"]) == n*(20, 80)[level]*54
        scores = dict(zip(reader.RULES, row["scores"], strict=True))
        assert scores[rule]-max(v for k, v in scores.items() if k != rule) > log(240)
