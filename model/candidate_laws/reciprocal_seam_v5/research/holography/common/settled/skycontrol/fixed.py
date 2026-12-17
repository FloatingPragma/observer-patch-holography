"""Check the fixed five-outcome construction and a finite truncation."""

import json
from math import comb, log, sqrt

import numpy as np
from flint import arb, ctx
from scipy.optimize import brentq
from scipy.stats import binom, hypergeom

from . import one

D = 0.2874
B = log(2)


def entropy(x):
    return -x * log(x) - (1 - x) * log(1 - x)


def flag(t):
    return 23 / 64 + t / 2


def target(t):
    h = flag(t)
    return B + (B - entropy(h) - D) / (1 - h)


def bias(t):
    return brentq(lambda p: entropy(p) - target(t), 1e-5, 0.49, xtol=2e-15)


def correction(t):
    h = flag(t)
    p = bias(t)
    d = B - entropy(h) - D
    a = 0.5 * log(h / (1 - h))
    j = 1 - h
    slope = a / j + 0.5 * d / j**2
    second = 0.25 / (h * j**2) + a / j**2 + 0.5 * d / j**3
    hp = log((1 - p) / p)
    return 0.5 * t * (1 - t) * (second + (slope / hp) ** 2 / (p * (1 - p))) / hp


def coefficients(n):
    return np.array([bias(i / n) - correction(i / n) / n for i in range(n + 1)])


def residual(t, p):
    h = flag(t)
    receiver = np.array([h, *([0.5 * (1 - h) * p, 0.5 * (1 - h) * (1 - p)] * 2)])
    assert min(receiver) > 0 and abs(receiver.sum() - 1) < 1e-14
    return float(-receiver @ np.log(receiver) + 2 * h * B - (3 * B - D))


def stationarity():
    # Two more interior stationary points on top of the original fair peak.
    with ctx.workprec(128):

        def point(t):
            def w(z):
                return [
                    comb(256, i) * z**i * (1 - z) ** (256 - i) for i in range(64, 75)
                ]

            q = w(t)
            h = arb(23) / 64 + t / 2
            p = (1 + sum(q) - sum(w(arb(9) / 32))) / 2
            slope = (
                sum(v * (i / t - (256 - i) / (1 - t)) for i, v in enumerate(q, 64)) / 2
            )
            return (
                ((1 - h) / h).log()
                + arb(2).log()
                + p * p.log()
                + (1 - p) * (1 - p).log()
            ) / 2 + (1 - h) * slope * ((1 - p) / p).log()

        scan = {t: point(arb(t) / 1000) for t in [257, 261, 270, 285]}
        assert scan[257] > 0 > scan[261] and scan[270] > 0 > scan[285]
        assert point(arb(9) / 32).contains(0)
        return {str(t): float(v) for t, v in scan.items()}


def run():
    a = 23 / 64
    b = 55 / 64
    hi = B - min(entropy(a), entropy(b))
    lo = log(4 / 3)
    assert hi < D < lo
    assert D - hi > B - entropy(0.49) and lo - D > entropy(1e-5)
    assert [float(one.triple(w)[0]) for w in one.WORDS] == [a, b]
    n0 = 10**24
    M = 10**26
    weight = 2 * M / n0**1.5 / (1 - 2**-1.5)
    assert weight + 2e13 / n0 < 1e-5
    cost = n0 + 4 * M / sqrt(n0) / (1 - 1 / sqrt(2))
    grid = np.linspace(0, 1, 101)
    rows = []
    words = one.balls.WORDS
    pts = [
        one.balls.matched(float(one.echo.exact(w)[0]))
        * float(one.echo.exact(w)[0]) ** 2
        for w in words
    ]
    for t in pts:
        assert abs(residual(t, bias(t))) < 1e-12
        rows.append([t, bias(t), residual(t, 0.5)])
    trials = {}
    for n in [16, 64, 256, 1024]:
        coeff = coefficients(n)
        lowest = float(min(coeff))
        coeff = np.maximum(1e-5, coeff)
        assert min(coeff) > 0 and max(coeff) < 1
        err = max(
            abs(residual(t, binom.pmf(np.arange(n + 1), n, t) @ coeff)) for t in grid
        )
        trials[str(n)] = [lowest, float(err)]
    # Check that degree elevation implements the expectation for every count.
    n = 16
    old = coefficients(n)
    new = coefficients(2 * n)
    elev = (
        hypergeom.pmf(
            np.arange(n + 1)[None, :], 2 * n, np.arange(2 * n + 1)[:, None], n
        )
        @ old
    )
    for t in grid:
        diff = binom.pmf(np.arange(2 * n + 1), 2 * n, t) @ (new - elev)
        direct = (
            binom.pmf(np.arange(2 * n + 1), 2 * n, t) @ new
            - binom.pmf(np.arange(n + 1), n, t) @ old
        )
        assert abs(diff - direct) < 1e-12
    return {
        "fixed_256_derivative_per_thousand": stationarity(),
        "reference_interval": [hi, lo],
        "chosen": D,
        "live_bias_unmodified_residual": rows,
        "bounded_copy_worst_grid_error": trials,
        "existence_bound_mean_extra_copies": cost,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
