"""Frozen binary forecasts for a different carrier, peer, delay and pair of ports."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from . import analysis, phase, read, release

HERE = Path(__file__).parent
PLAN = HERE / "forecast.json"
REPORT = HERE / "validation.json"


def evaluate(calibration):
    plan = json.loads(PLAN.read_text(encoding="utf-8"))
    times = tuple(plan["ticks"])
    assert times == release.TIMES and plan["starts_per_delay"] == release.PER_DELAY
    route = release.OTHER_ROUTE
    assert [0, route.holder, route.target] == plan["route"]
    assert route.collector == plan["first_collector"] and route.meter == plan["second_collector"]
    assert route.clock_peer == plan["clock_peer"]
    mesh = release.apparatus()[0][0]
    contacts = [tuple(x) for x in mesh.pair.tolist()]
    ports = tuple(mesh.port[contacts.index(edge)] for edge in ((0, 4), (4, 7)))
    assert ports == (5, 0)
    clocks = np.array(calibration["clock_counts"][0])
    step = calibration["from_records"]["step"]
    fixed = np.asarray(plan["move_by_first_payment_then_delay"])
    np.testing.assert_allclose(
        phase.moves(clocks, step, times, ports)[..., 0], fixed, atol=1e-12, rtol=0
    )
    direct = np.stack((fixed, 1 - fixed), axis=-1)
    unchanged = phase.moves(clocks, step, times)
    digest, rows = read.archive(release.OTHER)
    counts = np.zeros((2, 3, len(times), 2), dtype=int)
    for (arm, i), trial in zip(release.other_keys(), rows, strict=True):
        assert arm == 4
        n, _, delay, outcome, _ = read.observe(trial, contacts, route)
        j = i // release.PER_DELAY
        assert delay == times[j] and outcome in ("odd", "waiting", "insufficient_reserve")
        counts[i % 2, n, j, int(outcome != "odd")] += 1
    levels = counts.sum(2, keepdims=True)
    constant = levels / levels.sum(-1, keepdims=True)
    score = analysis.log_score(counts, direct)
    pooled = counts.sum(0)
    tails = [
        binomtest(int(cell[0]), int(cell.sum()), float(p)).pvalue
        for cell, p in zip(pooled.reshape(-1, 2), fixed.ravel(), strict=True)
    ]
    return dict(
        sha256=digest,
        counts=counts.tolist(),
        move=pooled[..., 0].tolist(),
        starts=pooled.sum(-1).tolist(),
        smallest_binomial_tail=float(min(tails)),
        gain_over_constant=score - analysis.log_score(counts, constant),
        gain_over_unchanged=score - analysis.log_score(counts, unchanged),
    )


if __name__ == "__main__":
    data = evaluate(json.loads(analysis.RESULT.read_text(encoding="utf-8")))
    REPORT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in data.items() if k != "counts"}))
