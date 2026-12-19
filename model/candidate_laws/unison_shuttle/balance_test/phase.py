"""Paired clock witnesses valid for any reciprocal scalar crossing phase."""

from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np

from . import clock
from .delivery import HERE, ROOTS

LIMIT = float(np.log(8400))
# Pairs are sorted into low-to-high, high-to-low. Outcomes 00 01 10 11.
BITS = np.array([[0.0, 0.0], [0, 1], [1, 0], [1, 1]])
DIRECTION = np.array([1.0, -1.0])
ANGLES = 2 * np.pi * np.arange(128) / 128
NORMAL = np.column_stack((np.cos(ANGLES), np.sin(ANGLES)))
NORMAL[abs(NORMAL) < 1.0e-14] = 0.0
RISK = np.array([1, 2, 4, 8, 16, 24, 28, 30, 31]) / 32
PAD = 1.0e-10


def groups(d):
    side = np.sign(d["j"] - d["i"])
    order = np.lexsort((-side, np.minimum(d["j"], d["i"]), d["t"]))
    x = order.reshape(-1, 2)
    assert np.all(side[x] == DIRECTION)
    np.testing.assert_array_equal(d["j"][x], d["i"][x[:, ::-1]])
    assert np.all(np.diff(d["t"][x], axis=1) == 0)
    assert np.all(abs(d["q"][x]).sum(1) == 1)
    return x


def ellipse(u, v):
    """The sign probabilities under a relative phase with opposite orientations."""
    a = abs(u) ** 2 + abs(v) ** 2
    z = np.conj(u) * v
    B = 2 * np.stack((z.real, -DIRECTION * z.imag), axis=-1)
    return a, B


def outcomes(p):
    return np.prod(np.where(BITS, p[:, None, :], 1 - p[:, None, :]), axis=-1)


def marginal(p, u, v):
    """Likelihood ratio against any separate phase on either directional reading."""
    q = np.clip(p, (abs(u) - abs(v)) ** 2, (abs(u) + abs(v)) ** 2)
    return outcomes(p) / outcomes(q) / (1 + PAD)


def support(a, B, n=NORMAL):
    # The nonnegative affine score has slope n and minimum zero over the square.
    offset = -np.minimum(n, 0).sum(1)
    value = offset[:, None] + n @ BITS.T
    mu = offset + a @ n.T
    s = np.hypot(B[:, :, 0] @ n.T, B[:, :, 1] @ n.T)
    return value, np.maximum(mu + s, 0) + PAD


def fit(p, u, v):
    """Choose an affine test using only settings, with one constant fallback."""
    a, B = ellipse(u, v)
    value, m = support(a, B)
    # A direction can only gain if its nominal mean exceeds the support.
    gain = p @ NORMAL.T + value[:, 0] - m
    count = len(p)
    best = np.zeros(count)
    coef = np.zeros((count, 4)) + 1
    i, j = np.nonzero(gain > 0)
    if len(i):
        design = outcomes(p)
        r = value[j] / m[i, j, None]
        for stake in RISK:
            f = (1 - stake) + stake * r
            profit = np.sum(design[i] * np.log(f), axis=1)
            # Take one maximum per pair without seeing its realized signs.
            first = np.flatnonzero(np.r_[True, i[1:] != i[:-1]])
            maxima = np.maximum.reduceat(profit, first)
            rows = i[first]
            mask = maxima > best[rows]
            same = profit == np.repeat(maxima, np.diff(np.r_[first, len(i)]))
            at = np.minimum.reduceat(np.where(same, np.arange(len(i)), len(i)), first)
            best[rows[mask]] = maxima[mask]
            coef[rows[mask]] = f[at[mask]]
    # Recheck the continuum constraint directly on the chosen coefficients.
    assert (coef > 0).all()
    np.testing.assert_allclose(
        coef[:, 0] + coef[:, 3], coef[:, 1] + coef[:, 2], rtol=1.0e-10, atol=1.0e-10
    )
    n = coef[:, [2, 1]] - coef[:, :1]
    sup = (
        coef[:, 0] + (n * a).sum(1) + np.linalg.norm((n[:, :, None] * B).sum(1), axis=1)
    )
    assert sup.max() <= 1 + 1.0e-10
    return coef


def evaluate(design, index, coef):
    z = np.log(coef)
    return dict(
        log_e=float(z[np.arange(len(index)), index].sum()),
        expected=float((design * z).sum()),
        informative=int((np.ptp(coef, axis=1) > 1.0e-9).sum()),
    )


def score(d):
    x = groups(d)
    p = d["p"][x, 0]
    design = outcomes(p)
    rows = []
    for j in range(1, 8):
        u, v = d["u"][x, j], d["v"][x, j]
        affine = fit(p, u, v)
        loose = marginal(p, u, v)
        index = (d["sign"][x] > 0).astype(int) @ np.array([2, 1])
        rows.append(
            dict(
                reciprocal=evaluate(design, index, affine),
                separate=evaluate(design, index, loose),
            )
        )
    return rows


def run(folder=HERE):
    return dict(
        plan=sha256((HERE / "PHASE_PLAN.md").read_bytes()).hexdigest(),
        records=sha256((folder / "records.json").read_bytes()).hexdigest(),
        cutoff=LIMIT,
        histories={s: score(clock.load(s, folder)) for s in ROOTS},
    )


if __name__ == "__main__":
    print(
        json.dumps(
            run(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE),
            indent=1,
            allow_nan=False,
        )
    )
