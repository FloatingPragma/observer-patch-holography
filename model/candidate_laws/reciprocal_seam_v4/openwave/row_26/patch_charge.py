"""When do three timed pair entropy slopes give the entire triple's slope?"""

import json
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ..consensus import area_action as a, duration_source as d, local_duration as local

OUT = Path(__file__).with_suffix(".json")
R = 1 / sqrt(7)
LOW, HIGH = (1 - R) / 2, (1 + R) / 2
SPECTRUM = np.array([0.0, LOW, HIGH])
RANKS = np.array([10, 8, 8])


def gap(s, include_odd=False):
    y = exp(R * s)
    return (
        16 * (LOW * y + HIGH / y)
        - 10
        - 8 * exp(-s) * (HIGH * y + LOW / y)
        + 2 * include_odd * exp(-s)
    )


def prepare():
    s = brentq(gap, 0, 1, xtol=1e-14)
    weights = RANKS * np.exp(-2 * s * SPECTRUM)
    weights /= weights.sum()
    return s, weights


def slope(p):
    return log((1 - p) / (2 * p))


def compare(weights, branches, visits):
    rho = sum(x * t for x, t in zip(weights, branches, strict=True))
    same = local.comparisons(rho)[0]
    repeat = d.repeat(rho, visits[0])
    p = 3 - 4 * repeat
    s = slope(p)
    # A pair-only prediction assuming timed consistency, before reading the ends.
    inferred_symmetric = 10 / (RANKS @ np.exp(-2 * s * SPECTRUM))
    c = np.log(weights[0] / 10 / (weights[1:] / 8))
    return dict(
        weights=weights.tolist(),
        repeat_at_16=repeat,
        odd=p,
        pair_slope=s,
        predicted_end_match=float((1 - 1.5 * (1 - inferred_symmetric) + 2 * p) / 2),
        measured_end_match=same,
        triple_slopes=c.tolist(),
        discrepancy=(c - 2 * s * SPECTRUM[1:]).tolist(),
    )


def run():
    chart = a.check_chart()
    visits = a.layer_matrices()
    f, q, x, y = d.setup(visits)
    branches = list(d.branches(f))
    s, weights = prepare()
    reference = sum(w * b for w, b in zip(weights, branches, strict=True))
    rival = weights + 0.1 * np.array([R, -HIGH, LOW])
    i, j = [a.WORDS.index(word) for word in [(1, 2, 1), (2, 1, 1)]]
    variation = np.zeros((27, 27))
    variation[i, j] = variation[j, i] = -1
    rates = []
    for sign in (-1, 1):
        rho = reference + sign * variation / 128
        assert np.linalg.eigvalsh(rho).min() > -1e-13
        out = []
        for gate in (*visits, visits[0]):
            out.append(d.repeat(rho, gate))
            rho = gate @ rho @ gate.conj().T
        rates.append(out)
    dp = -256 * (np.array(rates[1]) - rates[0])
    np.testing.assert_allclose(dp @ d.WEIGHTS, a.mean(variation, q), atol=2e-13)
    return dict(
        source=chart,
        reference=compare(weights, branches, visits),
        same_pairs=compare(rival, branches, visits),
        equal_channels=compare(RANKS / 26, branches, visits),
        nats_per_relative_radian=s / (pi / 2),
        coherent_trial=dict(
            repeats_minus_plus=rates,
            odds_slopes=dp.tolist(),
            simultaneous=s * a.mean(variation, x + y),
            timed=2 * s * float(dp @ d.WEIGHTS),
            triple=sum(
                -log(w / n) * int(n) * a.mean(variation, b)
                for w, n, b in zip(weights, RANKS, branches, strict=True)
            ),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
