"""One direct local variance comparison of the c5 energy in each chart.

Use a matrix square root, no free-mode sums or determinant formula.
Averages use independent Gaussian quadrature records on repeated copies.
"""

import argparse
import json
from math import log, sqrt

import numpy as np
from scipy.linalg import sqrtm

from ....receipts import matches
from .common import HERE, Wiring, inputs

TRIALS = 2**44
SEED = 2026121208
BANKS = 4096
T = log(2 * BANKS / 0.01)
EPS = 2 * sqrt(T / TRIALS) + 2 * T / TRIALS
KAPPA = 18
STEP = 1 / 3


def estimate(w, cuts, rng):
    chart = w.chart(*cuts)
    c = w.matrix(chart)
    a = np.array(chart.areas, float)
    h = c / np.sqrt(a)
    M = h.T @ h
    zero = np.sqrt(a / a.sum())
    rest = np.outer(zero, zero)
    assert np.linalg.norm(M @ zero) < 1e-11
    frequency = sqrtm(M - M @ M / 36 + rest)
    assert np.isrealobj(frequency)
    # Initial centered covariance and raw electric/flux readout.
    x = (np.linalg.inv(frequency) - rest) / 2
    y = (frequency - rest) / 2
    W = STEP * M / 2
    z = np.block([[x, x @ W], [W @ x, y + W @ x @ W]]) * KAPPA
    # Free evolution must preserve all covariances, including the raw cross.
    eye = np.eye(len(zero))
    step = np.block([[eye - STEP**2 * M, STEP * eye], [-STEP * M, eye]])
    assert np.max(abs(step @ z @ step.T - z)) < 1e-10
    xx, pp = z[: len(a), : len(a)], z[len(a) :, len(a) :]
    choices = [np.diag(h @ xx @ h.T), np.diag(pp), np.diag(M @ xx @ M)]
    estimate = exact = error = 0.0
    for values, gain in zip(choices, [1, 1, -(STEP**2) / 2], strict=True):
        assert np.min(values) > -1e-12
        true = np.maximum(values, 0)
        sample = true * rng.chisquare(TRIALS, len(true)) / TRIALS
        assert np.all(abs(sample - true) <= EPS * true + 1e-15)
        estimate += gain * np.sum(sample) / (2 * KAPPA)
        exact += gain * np.sum(true) / (2 * KAPPA)
        error += abs(gain) * np.sum(sample) * EPS / ((1 - EPS) * 2 * KAPPA)
    assert abs(estimate - exact) < error
    return estimate, error, exact, sum(map(len, choices))


def run():
    w = Wiring()
    expected = json.loads((HERE / "interaction.json").read_bytes())["finite"][
        "examples"
    ]
    rng = np.random.default_rng(SEED)
    examples = []
    banks = 0
    for case in expected:
        j = w.index(*case["endpoint"])
        results = []
        for i in [w.core[0], w.core[2]]:
            signs = [1, -1, -1, 1]
            arms = [estimate(w, cuts, rng) for cuts in ([], [i], [j], [i, j])]
            mean, error, exact, counts = np.array(arms).T
            mid = mean @ signs
            half = error.sum()
            value = exact @ signs
            assert abs(value - mid) < half and mid + half < 0
            banks += int(sum(counts))
            results.append((mid, half, value))
        # The two quoted positions were selected after surveying all pairs.
        v = np.array(results)
        assert np.max(abs(v[:, 2] - np.array(case["interaction"])[[0, 2]])) < 1e-10
        diff = v[0] - v[1]
        assert abs(diff[0]) > v[:, 1].sum()

        def bound(a, e):
            return [
                float(np.floor((a - e) * 1e8) / 1e8),
                float(np.ceil((a + e) * 1e8) / 1e8),
            ]

        examples.append(
            dict(
                site=case["endpoint"],
                Y=bound(*v[0, :2]),
                C=bound(*v[1, :2]),
                contrast=bound(diff[0], v[:, 1].sum()),
            )
        )
    assert banks <= BANKS
    return dict(
        meta=inputs(),
        virtual_trials=TRIALS,
        seed=SEED,
        banks=banks,
        relative_error=round(EPS, 11),
        examples=examples,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    result = run()
    if args.verify:
        assert matches(HERE / "counts.json", result)
        print("Verified local variance reads and the two signed comparisons.")
    else:
        print(json.dumps(result, indent=2))
