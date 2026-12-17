"""Independent price, three-axis writing clocks and a held redistribution."""

import json
from fractions import Fraction as F
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from ..sky import tangent
from . import delivery as d
from . import echo, path, radii

HERE = Path(__file__).parent
SEED = 202612171335
N = 1 << 27
TOSS = 1 << 24
HALF = 1 / 16
RIM = 0.75
ERR = 0.00029
CELLS = ("centre", "plus")


def projected(word):
    # Price every offer. Use only marked active calibration copies for angles.
    code = echo.basis(echo.COMPLEMENT)
    work, at = echo.budget(echo.packed(word), code)
    d.close(work.diagonal(), np.array([17.0, 17.0, 5.0]))
    action, after = echo.budget([echo.LEFT, echo.RIGHT], at)
    d.close(action, 2 * echo.ACTIVE)
    d.close(echo.strip(echo.ph.reverse(word)) @ after, code @ np.diag([-1j, -1j, 1]))
    reports = []
    for axis in d.sky.AXES:
        v = path.walk(path.analyze(axis)) @ after
        votes = [np.diag(v.conj().T @ d.branches(j)[2] @ v).real / 4 for j in range(4)]
        d.close(sum(votes), np.array([0.25, 0.25, 0]))
        reports.append(4 * (votes[0] + votes[1] - votes[2] - votes[3]))
    means = np.array(reports).T
    d.close(means[0], means[1])
    d.close(means[2], np.zeros(3))
    return means[0]


def signs(rng, mean, gain):
    misses = int(rng.negative_binomial(N, gain))
    pos = int(rng.binomial(N, (1 + mean) / 2))
    return {"misses": misses, "positive": pos, "observed": 2 * pos / N - 1}


def clock(rng, mean, gain):
    # In each renewal, either the first disagreeing pair ends the wait
    # (including simultaneous ties) or the fair counts meet first.
    dis = (1 - mean**2) / 2
    assert dis > 0
    pending = N
    counts = []
    while pending:
        hits = int(rng.binomial(pending, dis))
        pending -= hits
        ties = int(rng.binomial(pending, 1 / (2 * (1 + len(counts)))))
        pending -= ties
        counts.append([hits, ties])
    pairs = sum(i * (a + b) for i, (a, b) in enumerate(counts, 1))
    return {
        "first_disagreement_or_tie_only": counts,
        "pairs": pairs,
        "misses": int(rng.negative_binomial(2 * pairs, gain)),
        "rate": sum(a for a, _ in counts) / N,
        "ticks_per_pair": N / pairs,
    }


def gap(r, rim):
    assert 0 <= r < rim < 1
    return (1 - sqrt((1 - rim**2) / (1 - r**2))) / rim


def radial_estimate(values, err):
    return sqrt(sum(max(abs(x) + err, 0) ** 2 for x in values))


def price(rng, p):
    # Single uniformly selected pair. Check the odd outcome, not the tag.
    active = int(rng.binomial(N, p))
    odd = int(rng.binomial(active, 0.25))
    even = int(rng.binomial(N - active, 0.25))
    return {
        "issued": active,
        "odd": odd,
        "even": even,
        "misses": N - odd - even,
        "inferred": 4 * odd / N,
    }


def probability(i, orient):
    return 0.5 + (1 - 2 * i) * orient * HALF


def forecast(rng, means, step):
    rim = signs(rng, RIM, 0.5)
    ref = rim["observed"]
    cells = []
    bds = np.zeros(3)
    for i, mean in enumerate(means):
        angles = [signs(rng, u, 0.25) for u in mean]
        values = [rec["observed"] for rec in angles]
        prices = [price(rng, probability(i, s)) for s in (-1, 1)]
        delta = prices[1]["inferred"] - prices[0]["inferred"]
        weights = [
            gap(radial_estimate(values, -j * 2 * ERR), ref + j * 2 * ERR)
            for j in (-1, 0, 1)
        ]
        products = [b * (delta + h * 8 * ERR) for b in weights for h in (-1, 1)]
        bds += np.array([min(products), weights[1] * delta, max(products)]) / (4 * HALF)
        cells.append({"signs": angles, "prices": prices, "weight": weights})
    assert bds[0] > 0
    bds *= 2 * echo.K / (step + np.array([0.013, 0, -0.013]))
    return {"rim": rim, "cells": cells, "interval_and_estimate": bds.tolist()}


def calibration(rng, means):
    # Disjoint from all signs and odd counts used to make the forecast.
    rim = clock(rng, RIM, 0.5)
    contrast = signs(rng, RIM, 0.5)
    ref = contrast["observed"]
    cells = []
    for mean in means:
        axes = [clock(rng, u, 0.25) for u in mean]
        rates = [a["rate"] for a in axes]
        local = [sqrt(sum((x + j * ERR) ** 2 for x in rates) - 1) for j in (-1, 0, 1)]
        limits = [
            (1 - (rim["rate"] - j * ERR) / v) / (ref - j * 2 * ERR)
            for j, v in zip((-1, 0, 1), local, strict=True)
        ]
        assert 0 < min(limits) < max(limits) < 1
        cells.append(
            {
                "axes": axes,
                "local": local,
                "weight": limits,
                "ticket": round(TOSS * limits[1]),
            }
        )
    return {"rim": rim, "contrast": contrast, "cells": cells}


def counts(rng, number, p):
    bd = int(rng.binomial(number, p))
    a = int(rng.binomial(bd, 0.5))
    return np.array([a, bd - a, number - bd])


def entropy(probs):
    return -sum(x * log(x) for x in probs)


def read(rng, tickets, s):
    banks = []
    total = np.zeros(3, dtype=int)
    for i, ticket in enumerate(tickets):
        # Thin full D, B, blank outcomes independently after reading.
        offered = counts(rng, N, probability(i, s))
        passed = rng.binomial(offered, ticket / TOSS)
        fresh = counts(rng, N - int(passed.sum()), 0.5)
        total += passed + fresh
        banks.append(
            {
                "offered": offered.tolist(),
                "passed": passed.tolist(),
                "fresh": fresh.tolist(),
            }
        )
    assert sum(total) == 2 * N
    probs = total / (2 * N)
    assert min(probs) > 0.20 and max(probs) < 0.54
    return {"cells": banks, "totals": total.tolist(), "entropy": entropy(probs)}


def receiver(rng, tickets):
    lo, hi = [read(rng, tickets, s) for s in (-1, 1)]
    slope = (hi["entropy"] - lo["entropy"]) / (2 * HALF)
    width = 3 * 0.67 * ERR / HALF
    return {
        "low": lo,
        "high": hi,
        "interval_and_estimate": [slope - width, slope, slope + width],
    }


def unlocalized():
    # Original three inputs, one fixed survey rim. No word is sent.
    ref = tangent.counts(F(1, 2), 0, 0, F(3, 4))
    for s in (-1, 1):
        arms = [
            tangent.counts(F(1 - probability(i, s)), 0, 0, F(3, 4)) for i in range(2)
        ]
        for j in range(2):
            assert [
                (u + v) / 2 for u, v in zip(arms[0][j], arms[1][j], strict=True)
            ] == list(ref[j])
        for j in (2, 3, 4):
            assert sum(a[j] for a in arms) / 2 == ref[j]
    return {
        "pooled_inputs": [str(x) for x in ref[0]],
        "probabilities": [str(x) for x in ref[1]],
        "area": str(ref[2]),
        "exterior_bits": str(ref[3]),
    }


def costs(rng, first, pred, weights, held, pooled):
    # Stock and encoding precede enrollment. Treat each preparation as
    # a fresh replay, and restart the same encoding on a helper failure.
    signs_offers = sum(N + row["misses"] for c in pred["cells"] for row in c["signs"])
    clocks_offers = sum(
        2 * row["pairs"] + row["misses"] for c in weights["cells"] for row in c["axes"]
    )
    fresh = sum(
        sum(c["fresh"])
        for run in (held, pooled)
        for name in ("low", "high")
        for c in run[name]["cells"]
    )
    offers = {
        "signs": signs_offers,
        "odd": 4 * N,
        "clocks": clocks_offers,
        "receiver": 8 * N,
        "fresh": fresh,
    }
    return {
        k: {
            "offers": n,
            "missed_stock": int(rng.negative_binomial(n, first)),
            "missed_encoding": int(rng.negative_binomial(n, 0.5)),
        }
        for k, n in offers.items()
    }


def run():
    reg = d.check()
    phase = json.loads((HERE / "echo.json").read_text())
    assert reg["manifest"] == phase["manifest"] and reg["extract"] == phase["extract"]
    means = [projected(radii.BALANCED[k]) for k in CELLS]
    d.close(np.array(means), np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.0]]))
    rng = np.random.default_rng(SEED)
    pred = forecast(rng, means, phase["modular_step"])
    weights = calibration(rng, means)
    tickets = [c["ticket"] for c in weights["cells"]]
    control = [sum(tickets) // 2] * 2
    held = receiver(rng, tickets)
    pooled = receiver(rng, control)
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "ready_probability": reg["opening_ready_first_pass"],
        "seed": SEED,
        "trials": N,
        "error": ERR,
        "failure_bound_new": 2 * 64 * exp(-2 * N * ERR**2),
        "words": {k: radii.ROUTES[k] for k in CELLS},
        "predicted": pred,
        "clocks": weights,
        "held": held,
        "pooled": pooled,
        "rim_reader": unlocalized(),
        "preparation": costs(
            rng, reg["opening_ready_first_pass"], pred, weights, held, pooled
        ),
    }


if __name__ == "__main__":
    (HERE / "redistribution.json").write_text(json.dumps(run(), indent=2) + "\n")
