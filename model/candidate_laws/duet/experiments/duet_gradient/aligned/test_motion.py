from copy import deepcopy
from math import exp

import numpy as np
import pytest

from . import direction, motion, read, run


def independent_rates(arm, trial):
    """Sum the changing branches of the actual one-offer instrument."""
    sim = motion.opening(arm, trial)
    if arm < 2:
        for _ in range(motion.PAYMENT):
            sim.apply(motion.duet.Opportunity("reserve", 22, arm))
    sim.clear(lambda i: sim.apply(motion.duet.Opportunity("face", i, 0)), run.ORDER)
    initial = sim.hands.copy()
    rates = {}
    rng = np.random.default_rng(42)
    for k, kind in enumerate(("load", "face", "reserve")):
        size = len(sim.face_homes) if kind == "face" else len(sim.mesh.pair)
        choices = 5 if kind == "face" else 2
        for e in range(size):
            for bit in range(choices):
                op = motion.duet.Opportunity(kind, e, bit)
                copy = deepcopy(sim)
                replies = [{"answer": "ready"} for _ in sim.actors(op)]
                # Analyse the approval branch. Extra receiving tags are sampled
                # only after the gate and cannot change its chances.
                base = copy.measure

                def approve(spec, probabilities, outcomes, rng, recorded):
                    if len(spec) < len(replies):
                        return base(spec, probabilities, outcomes, rng, replies)
                    return base(spec, probabilities, outcomes, rng, None)

                copy.measure = approve
                event, answers = copy.compare(op, rng)
                if event["before"] == event["after"]:
                    assert np.max(abs(copy.hands[:, :3])) < 1e-10
                    continue
                chance = motion.duet.OFFER_WEIGHTS[k] / (size * choices)
                for answer in answers[: len(replies)]:
                    chance *= answer["probabilities"][0]
                key = e if event["outcome"] == "odd" else event["outcome"]
                rates[key] = rates.get(key, 0.0) + chance
    np.testing.assert_array_equal(initial, sim.hands)
    return rates


def test_all_approved_branches_predict_faster_side():
    for arm in range(4):
        rates = independent_rates(arm, 0)
        assert set(rates) == {5, 21, "transferred", "strict"}
        assert independent_rates(arm, 1) == pytest.approx(rates, abs=1e-13, rel=0)
        delta = (1, -1, 0, 0)[arm] * motion.PAYMENT * 16 / 60
        assert rates[21] / rates[5] == pytest.approx(exp(-delta / 32), abs=1e-13, rel=0)
    assert motion.Aligned(np.ones(20, int)).face_homes[5] == (0, 1, 5, 6, 15)
    assert read.response()[15] - read.response()[1] == pytest.approx(16 / 60)


def test_motion_readers_reject_incomplete_or_wrong_reports():
    with pytest.raises(ValueError, match="Bad face"):
        direction.forecast(["ff" * motion.METER])
    with pytest.raises(ValueError, match="Bad face"):
        direction.forecast(["00"])
    with pytest.raises(ValueError, match="Unexpected"):
        direction.counts([(8, "odd")])
    np.testing.assert_allclose(direction.forecast(["12" * motion.METER])[0], [64, 64])


def test_all_endings_and_first_movement_probabilities():
    groups = direction.records()
    expected = [
        (41044, 22693, 244, 132, 364, 284),
        (22479, 41106, 128, 222, 397, 277),
        (7739, 7753, 23, 19, 56, 30),
        (7774, 7732, 24, 24, 62, 18),
    ]
    results = []
    for arm, group in enumerate(groups):
        hits, pred = direction.forecast([row[0] for row in group])
        table, actual = direction.counts([row[1:3] for row in group])
        assert sum(table.values()) == motion.SIZE[arm]
        assert (
            *hits,
            table[1],
            table[15],
            table["strict"],
            table["transferred"],
        ) == expected[arm]
        chance = 1 / (1 + exp((0.6, -0.6, 0, 0)[arm]))
        for low, high in (pred, actual):
            assert low < chance < high
            assert (low <= 0.5 <= high) == (arm >= 2)
        results.append(table)
    slow, n, p = direction.slower_test(results)
    assert (slow, n) == (260, 726)
    assert 9.33e-15 < p < 9.35e-15
    for parity in (0, 1):
        split = [
            direction.counts([row[1:3] for row in group[parity::2]])[0]
            for group in groups[:2]
        ]
        assert direction.slower_test(split)[:2] == (130, 363)
