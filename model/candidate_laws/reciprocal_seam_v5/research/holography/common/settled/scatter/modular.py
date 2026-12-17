"""One calibrated three-outcome reference, delivered price and angle at held cuts."""

import json
from math import asin, log, sqrt
from pathlib import Path

import numpy as np

from . import delivery as d
from . import echo
from . import shells as s

HERE = Path(__file__).parent
SEED = 202612171324
TRIALS = 1 << 13


def unitaries():
    rng = np.random.default_rng(s.SEED)
    v = np.zeros((2, s.WORDS, 4), complex)
    for i in (0, 1):
        v[i, :, i] = 1
    for n in range(1, 65):
        flags = rng.integers(2048, size=s.WORDS, dtype=np.uint16)
        for vec in v:
            s.step(vec, flags)
        if n in s.STOPS:
            s.read_means(v[0], rng)
    d.close((v[0].conj() * v[1]).sum(axis=1), 0)
    return np.stack([s.angular(vec) for vec in v])


def count(rng, p, offered):
    bd = rng.binomial(offered, p, s.WORDS)
    left = rng.binomial(bd, 0.5)
    prices = rng.binomial(np.array([left, bd - left]), 0.25)
    blank = rng.binomial(offered - bd, 0.25)
    totals = [
        int(a.sum()) for a in (*prices, blank, offered - blank - prices.sum(axis=0))
    ]
    assert sum(totals) == offered * s.WORDS
    return prices, totals


def run():
    reg = d.check()
    reference = json.loads((HERE / "echo.json").read_text())
    assert reference["manifest"] == reg["manifest"]
    action = 2 * echo.K / reference["modular_step"]
    rng = np.random.default_rng(SEED)
    u = unitaries()
    reports = []
    ledger = []
    marked = []
    for axis in range(3):
        k, orders = count(rng, 0.5, s.SHOTS)
        assert k.min() > 0
        hits = rng.binomial(k, np.clip((1 + u[:, :, axis]) / 2, 0, 1))
        ledger.append([orders, hits.sum(axis=1).tolist()])
        reports.append(2 * hits / k - 1)
        marked.append(2 * hits.sum(axis=0) / k.sum(axis=0) - 1)
    estimates = np.stack(reports, axis=2)
    blind = np.stack(marked, axis=1)
    low, l = count(rng, 0.25, TRIALS)
    high, h = count(rng, 0.75, TRIALS)
    slope = 8 * (high - low) / TRIALS
    radius = np.linalg.norm(estimates, axis=2)
    mixed = np.linalg.norm(blind, axis=1)
    rows = []
    for R in s.CUTS:
        f = s.kernel(radius, R)
        total = (slope * f).sum(axis=0)
        rows.append(
            {
                "R": R,
                "target_nats": log(2) * s.balls.weight(asin(R)),
                "action_per_modular_unit": float(action * total.mean()),
                "exact_for_words": float(
                    log(2) * s.kernel(np.linalg.norm(u, axis=2), R).mean()
                ),
                "without_label": float(
                    action * np.mean(slope.sum(axis=0) * s.kernel(mixed, R))
                ),
                "se": float(action * total.std(ddof=1) / sqrt(s.WORDS)),
                "slope_error": float(
                    8 * f.max() * sqrt(log(10 / 1e-5) / (TRIALS * s.WORDS))
                ),
            }
        )
    total = (3 * s.SHOTS + 2 * TRIALS) * s.WORDS
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "seed": SEED,
        "words": s.WORDS,
        "axes_per_word": s.SHOTS,
        "price_per_word_per_p": TRIALS,
        "angular_counts": ledger,
        "low_counts": l,
        "high_counts": h,
        "preparation_retries": int(rng.negative_binomial(total, 0.5)),
        "stock_misses": [
            int(rng.negative_binomial(total, min(1.0, row[-1])))
            for row in d.path.hardware()[2]
        ],
        "modular_action": action,
        "mean_r2_labeled": float((radius**2).mean()),
        "mean_r2_blind": float((mixed**2).mean()),
        "price_slope_by_label": slope.mean(axis=1).tolist(),
        "weighted": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
