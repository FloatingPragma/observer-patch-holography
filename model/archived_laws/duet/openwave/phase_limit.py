"""A uniform tick bound on label errors and late phase sensitivity."""

from math import ceil, cosh, exp, log, sqrt
import json
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..receipts import same
from .row_04 import mobile

RECEIPT = Path(__file__).with_suffix(".json")


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    r = exp((1 - d.GAMMA) * d.BETA)
    rho = 1 / cosh((d.GAMMA - 1) * d.BETA / 2)
    assert abs(rho - 2 * sqrt(r) / (1 + r)) < 1e-14
    n = ceil(log(0.001) / log(rho))
    delay = ceil(log(0.001 / sqrt(1000)) / log(rho))
    assert rho**n <= 0.001 < rho ** (n - 1)
    assert rho**delay * sqrt(1000) <= 0.001 < rho ** (delay - 1) * sqrt(1000)
    sim = d.ExponentialRepair(np.ones(20, int), *d.graph())
    tests = []
    for q2 in (6, 7, 8, 13, 38, 100, 646):
        sim.reserve2[0] = q2
        probs, _ = sim.readiness_amplitudes(sim.store_levels(0))
        upper = probs[3]
        triplet = probs[1]
        assert abs(triplet / upper - r) < 1e-13
        # Score on actual ready and wait records. Under T the largest expected
        # multiplier is at the upper endpoint because the ready bet is larger.
        bets = np.array([exp(mobile.increment(q2, b) / 2) / (rho if b else 1) for b in (True, False)])
        assert bets[0] > bets[1]
        for p in probs[:3]:
            assert np.array([p, 1 - p]) @ bets <= 1 + 1e-13
        reverse = np.array(
            [exp(-mobile.increment(q2, b) / 2) / (rho if b else 1) for b in (True, False)]
        )
        assert np.array([upper, 1 - upper]) @ reverse <= 1 + 1e-13
        # Stable evaluation of the geometric sum through the next ready answer.
        wait = sqrt((1 - triplet) * (1 - upper))
        tick = sqrt(r) * (1 + wait) / (1 + r - triplet)
        assert 0 < tick <= rho + 1e-14
        tests.append(
            dict(
                price=q2 / 2, per_question=float(sqrt(upper * triplet) + wait), through_tick=float(tick)
            )
        )
    # Deleting readiness discrimination eliminates the strict contraction.
    assert 2 * sqrt(1) / (1 + 1) == 1
    return dict(
        maximum_ratio=r,
        uniform_factor=rho,
        ticks_for_one_in_a_thousand=n,
        ticks_for_unresolved_panel=delay,
        comparison=tests,
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Phase survival bound changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
