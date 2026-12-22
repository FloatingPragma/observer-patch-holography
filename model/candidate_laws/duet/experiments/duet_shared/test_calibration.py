"""Check the inference by enumerating the possible reports of each pair."""

from collections import Counter
from copy import deepcopy
from math import exp, isclose

import pytest

from . import blind, calibrate, candidate, confidence, flight, phase


def responses(sim, edge):
    # Evaluate all supported branches for two first answers.
    op = phase.event(sim, edge, 0)
    masses = [1.0]
    if isinstance(sim, candidate.SharedRepair):
        masses = [
            w for mask, w in candidate.masks([int(sim.reserve2[h]) - 6 for h in edge])
        ]
    hist = Counter()
    left = 0.0
    for mass in masses:
        for i, j in [(0, 0), (0, 1), (1, 0), (1, 1)]:
            if len(masses) > 1 and any(
                x == 0 and left + mass / 2 >= candidate.chance(int(sim.reserve2[h]) - 6)
                for h, x in zip(edge, (i, j), strict=True)
            ):
                continue
            _, records = deepcopy(sim).compare(
                op, phase.Selected((i, j), left + mass / 2)
            )
            hist[1 - i, 1 - j] += (
                mass * records[0]["probabilities"][i] * records[1]["probabilities"][j]
            )
        left += mass
    assert isclose(sum(hist.values()), 1.0)
    return hist


@pytest.mark.parametrize("name", flight.LAWS)
def test_infer_hidden_reserve_and_predict_motion(name):
    rates = []
    for high in (False, True):
        sim = blind.preparation(name, high, 1)
        forecast = calibrate.prediction(responses(sim, (0, 1)), responses(sim, (6, 15)))
        receiver = forecast["receiver"]
        assert isclose(receiver["p"], exp(-3.5 / 16))
        held = responses(sim, (0, 6))
        assert isclose(forecast["per_offer"], held[1, 1])
        assert isclose(forecast["conditional"], held[1, 1] / (held[1, 1] + held[1, 0]))
        rates.append(receiver["a"])
    expected = exp(5 / 32) if name == candidate.NAME else 1.0
    assert isclose(rates[0] / rates[1], expected)


def test_reference_must_be_slow_enough():
    sim = blind.preparation(candidate.NAME, True, 1)
    sim.reserve2[15] = 6
    sim.energy2 = sim.total()
    # With a reference that is always admitted there is no contrast.
    wrong = calibrate.prediction(responses(sim, (0, 1)), responses(sim, (6, 15)))
    assert isclose(wrong["receiver"]["a"], 1.0)
    assert abs(wrong["per_offer"] - responses(sim, (0, 6))[1, 1]) > 0.1


def test_readers_do_not_need_the_coins_or_prices():
    keys = set()
    for seed in range(1042, 1150):
        events = blind.experiment(candidate.NAME, True, seed)
        calibrate.check(events, candidate.NAME, True, seed)
        result = blind.observation(events)
        keys.add(result[0])
        for _, packet, readings in events:
            for when in ("before", "after"):
                # Waiting can reuse the same snapshot at both ends.
                packet[when].pop("reserve2", None)
                assert "reserve2" not in packet[when]
            for r in readings:
                r[3] = None
        assert blind.observation(events) == result
    assert keys == {"other", "0", "6", "motion"}


def test_clock_intervals():
    hist = Counter({(1, 1): 1628, (1, 0): 517, (0, 1): 46, (0, 0): 482})
    clock = calibrate.clock(hist)
    arms = dict.fromkeys(("low", "high"), dict(receiver=clock))
    lo, hi = confidence.projected(arms)
    assert lo < 0 < hi and isclose(-lo, hi)
    assert confidence.binomial(0, 0, 0.01) == (0, 1)
    with pytest.raises(ValueError):
        confidence.binomial(4, 3, 0.01)
