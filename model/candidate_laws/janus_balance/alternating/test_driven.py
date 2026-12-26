"""Audit the support, the held source and the actual native service."""

from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import pytest

from ...janus import network
from .. import audit, sign_channel
from ..exact import Q
from . import drive_trial, law, routed, same, trial


def receipt(name="driven"):
    return json.loads(Path(__file__).with_name(name+".json").read_text(encoding="utf-8"))


def turn(v):
    return law.mix(2*law.inner(v, law.M)/law.D, law.M, -1, v)


def test_native_budget_and_symmetry():
    odds = set()
    for p, orientation, k in product(network.ports, (False, True), range(-11, 12)):
        v = law.responses(p, orientation, k)
        u = turn(v)
        assert turn(u) == v
        assert law.inner(u, u) == 1
        assert law.inner(law.M, u) == law.inner(law.M, v)
        for q in network.ports:
            odds.add((1+law.inner(u, law.direction(q)))/2)
    assert len(odds) == 726
    assert max(len(sign_channel.compile_reply(p, limit=19))-1 for p in odds) == 19
    record = law.Record(5, True, -2, True)
    rule = law.decision(record, (7, 1), turned=True)
    assert len(rule) == 20
    weights = sign_channel.counts(19)
    expected = (1+law.inner(turn(law.responses(5, True, -2)), law.direction(7)))/2
    assert sum(a*b for a, b in zip(rule, weights, strict=True)) == expected
    with pytest.raises(ValueError):
        sign_channel.compile_reply(expected, limit=18)
    # No permutation of the native settings realizes the whole turn.
    assert turn(law.direction(1)) not in [law.direction(p) for p in network.ports]


def test_both_potential_means_at_the_same_port():
    from .. import return_rule

    for a, b, q in product((-1, 1), (-1, 1), network.ports):
        v = trial.update(trial.update(return_rule.port(1), a, True), b, False)
        for flipped, mean in enumerate(drive_trial.means(a+b, q)):
            table = trial.probabilities(v, True, q, bool(flipped))
            weights = sign_channel.counts(len(table)-1)
            assert sum(p*t for p, t in zip(weights, table, strict=True)) == (1+mean)/2


def test_challenge_geometry():
    near, distances, _ = audit.shells(0)
    panel = drive_trial.design()
    assert len(panel) == 6
    for i, h, j, a, b, factors in panel:
        assert near[h][near[h].index(i)-1] == j
        assert near[j][(near[j].index(h)+1) % 3] == a
        assert b != j and distances[h][a] == 2
        assert sum(src == a and dst == b for src, dst in factors) == 1
    with pytest.raises(ValueError):
        routed.settle(0, 0, paired=True, drive="turn")
    with pytest.raises(ValueError):
        routed.settle(0, 0, drive="unknown")


@pytest.mark.parametrize("index", range(4))
def test_settled_books(index):
    arm = ("turn", "settings")[index % 2]
    if index < 2:
        assert same.collect(arm) == (receipt()[index], receipt("same")[index])
    else:
        assert drive_trial.collect(1, arm) == receipt()[index]


def scalar(x):
    return float(x.a)+sqrt(5)*float(x.b)


def scores(row):
    seen = z = expected = residual = 0
    g = law.G
    for k, q, base, source, answer, n in row["rows"]:
        direct, flipped = drive_trial.means(k, q)
        delta = base*(direct-flipped)
        assert abs(delta) >= Q(9)/10
        signed = 1 if delta > 0 else -1
        active = row["arm"] == "turn"
        predicted = flipped if active and base*source < 0 else direct
        observed = signed*(source-g)*answer/(1-g*g)
        z += n*observed
        expected += n*(abs(delta)/2 if active else Q())
        residual += n*(answer-predicted)
        seen += n
    assert seen == 512
    return tuple(scalar(x)/seen for x in (z, expected, residual))


def test_source_response():
    radius = sqrt(2*log(160)/512)
    bound = radius/(1-1/sqrt(5))
    for row in receipt()[:2]:
        score, target, residual = scores(row)
        assert abs(score-target) <= bound
        assert abs(residual) <= radius
        if row["arm"] == "turn":
            assert score > bound
            assert target >= .45
            assert .4*(score-bound)**2 >= .0273
        else:
            assert target == 0


def simultaneous(rows):
    results = []
    for row in rows:
        n = score = target = 0
        for sign, q, first, second, count in row["rows"]:
            a, b = drive_trial.means(sign, q)
            weight = 1 if a > b else -1 if a < b else 0
            score += count*weight*(first-second)
            if row["arm"] == "turn":
                target += count*abs(a-b)
            n += count
        results.append((n, score/(2*n), scalar(target)/(2*n) if target else 0,
                        sqrt(2*log(80)/n)))
    return results


def test_common_detector():
    rows = receipt("same")
    for row, original in zip(rows, receipt()[:2], strict=True):
        assert row["sha256"] == original["sha256"]
        assert row["arm"] == original["arm"]
    results = simultaneous(rows)
    for n, score, target, radius in results:
        assert n > 0
        assert abs(score-target) <= radius
    assert results[0][1]-results[0][3] > results[1][1]+results[1][3] > 0
