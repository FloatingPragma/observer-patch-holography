"""Predict an unused angular band from its own past with parameters learned on lower bands."""

from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import toeplitz
from scipy.optimize import brentq
from scipy.special import spherical_jn
from scipy.stats import norm

from .. import records
from . import read

HISTORY = 16
PREFIX = 128
ALPHA = 0.01 / 72
FAMILIES = ("ball", "surface", "fixed", "exponential")
COMPARISONS = [
    ("ball", x) for x in ("surface", "fixed", "exponential", "ridge", "zero")
] + [(x, "zero") for x in ("surface", "fixed", "exponential", "ridge")]


@lru_cache(maxsize=3)
def roots(ell):
    def f(x):
        return spherical_jn(ell, x, derivative=True)

    x = np.arange(0.1, 40, 0.1)
    idx = np.flatnonzero(f(x[:-1]) * f(x[1:]) < 0)
    if len(idx) < 8:
        raise ValueError("missing radial mode")
    return np.array([brentq(f, x[i], x[i + 1]) for i in idx[:8]])


def covariance(family, ell, c, gamma, A, q):
    if family == "fixed":
        ell = 1
    if family in ("ball", "fixed"):
        freq = roots(ell)
        weights = freq ** (-q) / (1 - ell * (ell + 1) / freq**2)
        weights /= weights.sum()
    elif family in ("surface", "exponential"):
        freq = np.array([np.sqrt(ell * (ell + 1))])
        weights = np.ones(1)
    else:
        raise ValueError("unknown family")
    lag = np.arange(HISTORY + 8)
    return A * np.exp(-gamma * lag) * (np.cos(c * lag[:, None] * freq) @ weights)


def weights(kernel, h):
    gram = toeplitz(kernel[:HISTORY]) + np.eye(HISTORY)
    lag = np.arange(HISTORY, 0, -1)[:, None] + np.arange(h)
    return np.linalg.solve(gram, kernel[lag].sum(1))


def windows(values, h):
    stack = np.lib.stride_tricks.sliding_window_view(values, HISTORY + h, axis=0)
    return stack[:, :, :HISTORY].reshape(-1, HISTORY), stack[:, :, HISTORY:].sum(
        2
    ).ravel()


def train(prefix):
    if prefix.shape != (128, 8):
        raise ValueError("exactly the prefix and training band required")
    training = [windows(v, 1) for v in (prefix[:, :3], prefix[:, 3:])]
    fits = {}
    for family in FAMILIES:
        speeds = [i / 200 for i in range(1, 25)]
        if family == "surface":
            speeds += [0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8]
        if family == "exponential":
            speeds = [0.0]
        powers = (0, 2) if family in ("ball", "fixed") else (0,)
        best = None
        for q, c, gamma, A in product(
            powers, speeds, (0, 0.03, 0.1, 0.3), (0.03, 0.1, 0.3, 1, 3)
        ):
            loss = 0.0
            for ell, (matrix, y) in enumerate(training, 1):
                w = weights(covariance(family, ell, c, gamma, A, q), 1)
                loss += np.sum((y - matrix @ w) ** 2)
            if best is None or loss < best["loss"]:
                best = dict(q=q, c=c, gamma=gamma, A=A, loss=loss)
        fits[family] = best
    return fits


def rules(fits, prefix, h):
    models = {}
    for family, params in fits.items():
        par = {k: params[k] for k in ("c", "gamma", "A", "q")}
        models[family] = weights(covariance(family, 3, **par), h)
    x, y = windows(prefix, h)
    models["ridge"] = np.linalg.solve(x.T @ x + len(y) * np.eye(HISTORY), x.T @ y)
    models["zero"] = np.zeros(HISTORY)
    return models


def forecast(rules, past):
    if past.shape[1:] != (HISTORY, 7):
        raise ValueError("expected 16 preceding reports in seven directions")
    return {name: np.einsum("btd,t->bd", past, w) for name, w in rules.items()}


def gain(target, p, q):
    return float(np.sum((target - q) ** 2 - (target - p) ** 2))


def contrast(x, y, magnetic, electric, h, R):
    delta = x - y
    sizes = 2.0 ** (-np.arange(21))
    width = np.min(
        np.log(2 * len(sizes) / ALPHA) / sizes + 2 * sizes * h * np.sum(delta**2)
    )
    # Each shared electric endpoint appears once with each sign.
    edges = np.diff(
        delta, axis=0, prepend=np.zeros_like(delta[:1]), append=np.zeros_like(delta[:1])
    )
    v = 12 * np.sum((edges @ R) * edges)
    return dict(
        magnetic=dict(gain=gain(magnetic, x, y), width=width),
        electric=dict(
            gain=gain(electric, x, y), width=norm.isf(ALPHA / 2) * np.sqrt(v)
        ),
    )


def panel(h, models, field, y, j, sigma):
    starts = np.arange(PREFIX, len(field) - h, h)
    past = field[starts[:, None] - np.arange(HISTORY, 0, -1)]
    pred = forecast(models, past)
    # Read the independent outcomes only after computing every forecast.
    t = starts[:, None] + np.arange(h)
    magnetic = field[t].sum(axis=1)
    electric = (y[starts + h] - y[starts] - j[t].sum(axis=1)) / sigma
    R = np.diag(sigma**-2)
    return dict(
        h=h,
        blocks=len(starts),
        last=int(starts[-1] + h),
        rules={k: v.tolist() for k, v in models.items()},
        comparisons=[
            dict(
                first=a,
                second=b,
                **contrast(pred[a], pred[b], magnetic, electric, h, R),
            )
            for a, b in COMPARISONS
        ],
    )


def score(y, H, J, R):
    sigma = np.sqrt(np.diag(R))
    np.testing.assert_allclose(R[8:, 8:], np.diag(sigma[8:] ** 2), atol=1e-12)
    for a, b in ((0, 3), (3, 8), (8, 11), (11, 15)):
        np.testing.assert_allclose(
            R[a:b, a:b], sigma[a] ** 2 * np.eye(b - a), atol=1e-12
        )
    prefix = H[:PREFIX, :8] / sigma[:8]
    fits = train(prefix)
    return dict(
        fits=fits,
        panels=[
            panel(
                h,
                rules(fits, prefix, h),
                H[:, 8:] / sigma[8:],
                y[:, 8:],
                J[:, 8:],
                sigma[8:],
            )
            for h in (1, 8)
        ],
    )


def run(long_root, short_root):
    out = dict(plan=records.booking.digest(read.HERE / "RADIAL_PLAN.md"), alpha=ALPHA)
    for key, root in (("long", long_root), ("short", short_root)):
        digest, (y, H, J, _, _, _, R) = read.load(root, key)
        out[key + "_digest"] = digest
        out[key] = score(y, H, J, R)
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
