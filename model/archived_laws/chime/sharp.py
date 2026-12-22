"""An independent matched detector after the noisy eighth moment proved inconclusive."""

from __future__ import annotations
import json

import numpy as np

from . import memory
from .conditioning import modes


def _read(log, basis, rng, n, left, right):
    """Batched site-by-site Gaussian comparison circuits with a sharp final read.

    The reader keeps the three coefficients needed for two smooth comparisons.
    Terminal readout is destructive. Nothing follows it on this trial.
    """
    k, V, B = basis
    indices = k < k[0] * (1 + 1e-7)
    assert indices.sum() == 3
    k = k[indices]
    V = V[:, indices]
    work = B @ V / np.sqrt(k)
    v1, v2 = [V[i] / np.linalg.norm(V[i]) for i in (left, right)]
    weights = np.stack([v1, v2], axis=-1)
    h = memory.H
    s, rounds = memory.settings(log["level"])
    x, p = rng.normal(size=(2, n, len(V))) / np.sqrt(2)
    p += memory.impulse(log)
    # Run the estimator alongside the sampler. It only gets the pointer messages.
    xm = np.zeros((n, 3))
    pm = np.broadcast_to(memory.impulse(log) @ V, (n, 3)).copy()
    a, b, c = np.full(3, 0.5), np.full(3, 0.5), np.zeros(3)
    for _ in range(rounds):
        for half in range(2):
            f = x @ B.T
            y = f + rng.normal(size=f.shape) / np.sqrt(s)
            p += (-h / 2 * f + np.sqrt(s / 4) * rng.normal(size=f.shape)) @ B
            S = a * k + 1 / s
            e = y @ work - np.sqrt(k) * xm
            xm, pm = xm + a * np.sqrt(k) * e / S, pm + c * np.sqrt(k) * e / S
            a, b, c = (
                a - a * a * k / S,
                b - c * c * k / S + s * k / 4,
                c - a * c * k / S,
            )
            d = h * k / 2
            pm -= d * xm
            b, c = b - 2 * d * c + d * d * a, c - d * a
            if half == 0:
                v = p + rng.normal(size=p.shape) / np.sqrt(2 * s)
                x += h * p + rng.normal(size=p.shape) * np.sqrt(s / 2)
                S = b + 1 / (2 * s)
                e = v @ V - pm
                xm, pm = xm + c * e / S, pm + b * e / S
                a, b, c = a - c * c / S + s / 2, b - b * b / S, c - b * c / S
                xm += h * pm
                a, c = a + 2 * h * c + h * h * b, c + h * b
    # The last observable on every corner is X itself. No disturbance-free copy.
    return np.stack([x @ V @ weights, xm @ weights], axis=1)


def measure(log, batch=512, repeats=128):
    seed = 186413
    rng = np.random.default_rng(seed)
    basis = modes(log)
    left, right = log["faces"][0][:2]
    reports = np.concatenate(
        [_read(log, basis, rng, batch, left, right) for _ in range(repeats)]
    )
    return dict(seed=seed, batch=batch, at=[left, right], reports=reports)


def _compare(data):
    fit, observed = np.split(data, 2)
    # Independent calibration of each width and one cross moment. No fitted scale.
    a, b = np.mean(fit**2, axis=0)
    C = np.mean(fit[:, 0] * fit[:, 1])

    def ab(x, var):
        return (
            np.sqrt(2) * (x * x - var),
            4 * np.pi / np.sqrt(3) * (x**4 - 6 * var * x * x + 3 * var**2),
        )

    al, bl = ab(observed[:, 0], a)
    ar, br = ab(observed[:, 1], b)
    return np.array(
        [
            C,
            4 * C**2,
            (al * ar).mean(),
            128 * np.pi**2 * C**4,
            (bl * br).mean(),
            (al * br).mean(),
            (bl * ar).mean(),
        ]
    )


def decode(raw):
    values = raw["reports"][:, 0] - raw["reports"][:, 1]
    n = len(values)
    estimates = _compare(values)
    blocks = np.arange(n) % 64
    jk = np.stack([_compare(values[blocks != i]) for i in range(64)])

    def se(v):
        return float(v.std() * np.sqrt(63))

    def test(i, j):
        return dict(
            predicted=float(estimates[i]) if i else 0.0,
            measured=float(estimates[j]),
            difference_se=se(jk[:, j] - jk[:, i]) if i else se(jk[:, j]),
        )

    # Suppress the fourth-power channel on the right, retaining its calibration.
    return dict(
        trials=n,
        at=list(map(int, raw["at"])),
        covariance=float(estimates[0]),
        alpha=test(1, 2),
        beta=test(3, 4),
        left_right=test(0, 5),
        right_left=test(0, 6),
        mute_beta_difference=float(estimates[3]),
        mute_beta_se=se(jk[:, 3]),
    )


if __name__ == "__main__":
    from .acquire import ROOT

    path = ROOT / "1"
    raw = measure(json.loads((path / "home.json").read_text()))
    np.savez_compressed(path / "sharp.npz", **raw)
    print(decode(raw))
