"""A moving half leaves the source price when debited."""

from math import log

import numpy as np
import pytest

from model.candidate_laws.duet.experiments.duet_paid import read
from . import execute, forecast, weigh
from .test_rate import saved


def test_direct_tails_match_all_confidence_sets():
    for panel in saved("results.json")["panels"]:
        for hits, interval in zip(panel["hits"], panel["ranges"], strict=True):
            assert weigh.integer_interval(hits, panel["trials"]) == interval["grid"]
    with pytest.raises(ValueError):
        weigh.integer_interval(2, 1)


def test_work_from_questions_only():
    result = weigh.report()
    read.compare(result, saved("weight.json"))
    assert result["sha256"] == saved("results.json")["sha256"]
    assert len(result["readings"]) == 8
    for p in result["readings"]:
        assert p["permits_settled"]
        if p["setting"] == "strong":
            assert p["halves"] == [18, 20] and p["permits_all"]
        else:
            assert p["halves"] == [4, 4] and not p["permits_all"]
    with pytest.raises(ValueError):
        weigh.weigh([[31] * 12] * 4608)
    assert weigh.weigh([[0] * 12] * 4608)["halves"][1] is None


def test_price_disappears_on_debit_and_returns_at_capture():
    def weight(sim):
        result = 0.0
        for h in range(20):
            prices, _ = sim.readiness_prices(h, sim.store_levels(h))
            p = sim.readiness_amplitudes(prices)[0][4]
            result -= 64 * log(p / forecast.P0)
        return result

    for index, name in enumerate(execute.SETTINGS):
        for h in range(20):
            rng = np.random.default_rng([execute.SEED, index])
            sim, _ = execute.opening(name, rng)
            initial = sim.energy2 - 120
            assert abs(weight(sim) - initial) < 1e-10
            sim.debit()
            assert abs(weight(sim) - (initial - 1)) < 1e-10
            sim.deposit(h)
            assert abs(weight(sim) - initial) < 1e-10
