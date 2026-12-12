"""Cross-check projector, tails and angle budgets without a Hilbert cutoff in the proof."""

from fractions import Fraction
import json
from math import factorial

import numpy as np
from scipy.linalg import expm

from . import study


def test_replay():
    assert study.run() == json.loads(study.FILE.read_text())


def test_binary():
    # Rebuild sharp impulse projections in seam coordinates. Exponentiate
    # one-mode generators and multiply their zero-count amplitudes.
    data = json.loads(study.FILE.read_text())
    t, c, A, *_ = study.transfer.receiver.local.src.chart(1)
    C = c.toarray()
    k, v = np.linalg.eigh((C / A) @ C.T)
    k, v = k[-26:], v[:, -26:]
    e = np.sqrt(4 * k - k * k / 9)
    i, j = [t.seams.index(tuple(x)) for x in data["contacts"]]
    a, b = v[[i, j]] / np.sqrt(2 * e)
    assert max(abs(a * b - np.array(data["reference"]) / study.UNIT)) < 1e-12
    assert 1.99 < e[0]
    z = np.diag(np.sqrt(np.arange(1, 15)), 1)
    for idx, amp in enumerate([a, b, a + b, a - b]):
        entry = np.array([expm(h * (z.T - z))[0, :2] ** 2 for h in amp])
        observed = [entry[:, 0].prod()]
        for m in range(26):
            q = entry[:, 0].copy()
            q[m] = entry[m, 1]
            observed.append(np.prod(q))
        assert (
            max(abs(np.array(observed) - np.array(data["empty"][idx]) / study.UNIT))
            < 1e-12
        )
        if idx >= 2:
            assert (
                max(
                    abs(
                        np.array(observed)
                        - np.array(data["forecast"][idx - 2]) / study.UNIT
                    )
                )
                < 3e-12
            )


def test_budget():
    # Sharp binary extremizers on the unit circle, applying the error
    # again to the experimental rate before taking a quotient.
    d = json.loads(study.FILE.read_bytes())
    C = np.asarray(d["reference"]) / study.UNIT
    target = np.asarray(d["target"]) / study.UNIT
    rates = np.asarray([[study.UNIT] + [0] * 26, *d["empty"]]) / study.UNIT
    assert np.all((rates >= 0) & (rates <= 1))
    for bank in d["budgets"]:
        eps = bank["failure"] / study.UNIT
        err = bank["rate_error"] / study.UNIT
        x = np.sqrt(rates * (1 - eps))
        y = np.sqrt((1 - rates) * eps)
        low = np.maximum(0, np.maximum(0, x - y) ** 2 - err)
        high = np.minimum(1, np.where(rates >= 1 - eps, 1, (x + y) ** 2) + err)
        left = low[:, 1:] / high[:, 0, None]
        right = high[:, 1:] / low[:, 0, None]
        leftp = (left[[0, 1, 2, 3]].sum(axis=0) - right[[0, 1, 2, 4]].sum(axis=0)) / (
            4 * C
        )
        rightp = (right[[0, 1, 2, 3]].sum(axis=0) - left[[0, 1, 2, 4]].sum(axis=0)) / (
            4 * C
        )
        low_product = np.minimum(leftp, rightp)
        high_product = np.maximum(leftp, rightp)
        assert np.min(low_product - np.asarray(bank["low"]) / study.UNIT) > 0
        assert np.min(np.asarray(bank["high"]) / study.UNIT - high_product) > 0
        assert (np.flatnonzero(target > high_product) + 1).tolist() == bank["exclude"]
    assert [len(x["exclude"]) for x in d["budgets"]] == [26, 14, 11]


def test_burst():
    data = json.loads(study.FILE.read_bytes())
    step = int(data["step"])
    # Conditional two-point lottery before mixing with its idle outcome.
    for n in [3, 4, 5, 100, 10**9]:
        hi = n + step * n * (n - 1)
        q = Fraction(n - 2, hi - 2)
        assert 0 < q < 1
        assert (1 - q) * 2 + q * hi == n
        assert (1 - q) * 4 + q * hi**2 == n * n + step * n * (n - 1) * (n - 2)
    # Independent displaced-number probabilities summed directly.
    prior = json.loads(study.transfer.charges.FILE.read_bytes())
    U = study.UNIT
    p, q = [np.asarray(c["displacement_power"]) / U for c in prior["cases"]]
    e = np.asarray(data["work"]) / U
    C = np.asarray(data["reference"]) / U
    factor = np.asarray(data["lottery"]) / U * step / data["leak_denominator"]
    for j, key in enumerate(["forward", "reverse"]):
        innovation = np.zeros(27)
        for mean in [p, q, p + q + (-1) ** j * 2 * C]:
            for n in range(3, 19):
                prob = np.exp(-mean) * mean**n / factorial(n)
                variance = factor * e * e * n * (n - 1) * (n - 2)
                innovation += sum(variance * prob) / 4
                innovation[1:] += variance * prob * ((n - mean) ** 2 / mean - 1) / 4
        comparison = (
            np.array(data["burst_second"][j]) - prior["pair"]["native"][key]["second"]
        ) / U
        assert max(abs(innovation - comparison)) < 1e-9
    assert np.max(abs(np.asarray(data["burst_gain"]) - data["target"])) < 1.0e4
