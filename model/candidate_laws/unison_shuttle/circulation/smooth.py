"""Quadratic response on low graph harmonics with simultaneous Gaussian error bounds."""

from pathlib import Path
import json
import sys

import numpy as np
from scipy.stats import chi2

from .. import records
from . import neighbor, replicate, sign, larger

ALPHA = 0.01 / 62
RANKS = (3, 8, 15, 24, 35)


def basis(info):
    sign.topology(info)
    faces = np.asarray(info["faces"])
    adjacency = np.zeros((642, 642))
    adjacency[faces, np.roll(faces, 1, axis=1)] = 1
    m = adjacency.sum(1)
    spectrum, u = np.linalg.eigh(np.diag(m) - adjacency)
    for r in (0,) + RANKS:
        if spectrum[r + 1] - spectrum[r] < 1e-7:
            raise ValueError("split eigenspace")
    return spectrum, m, u[:, 1:36]


def tracefree(k, m, u):
    a, b, c = u[:, :3].T
    # Any independent set of five contrasts spans the trace-free test.
    contrasts = np.array([a * b, a * c, b * c, a * a - b * b, a * a - c * c]) / m
    z = np.linalg.qr(contrasts.T)[0]
    if np.linalg.matrix_rank(contrasts) != 5:
        raise ValueError("incomplete trace-free detector")
    return k @ z / np.sqrt(neighbor.VAR)


def panel(y, degree, vectors):
    leverage = (vectors**2).sum(1)
    tr = np.sum((leverage / degree) ** 2)
    op = leverage.max() / degree.min() ** 2
    width = np.sqrt(neighbor.VAR / len(y)) * (
        np.sqrt(tr) + np.sqrt(2 * op * np.log(1 / ALPHA))
    )
    q = vectors.T @ ((y.mean(0) / degree)[:, None] * vectors)
    spec = np.linalg.eigvalsh(q)
    return dict(
        rank=len(spec),
        smallest=spec[0],
        largest=spec[-1],
        error=width,
        lower=spec[0] - width,
        upper=spec[-1] + width,
    )


def compare(info, tape):
    if "seed" in info:
        raise ValueError("use sealed survey")
    spec, m, u = basis(info)
    k = tape["rate"] @ [2 / 15, 0, 3 / 10, 0]
    z = tracefree(k, m, u)
    scores = []
    for n in (1, 4):
        for i in range(n):
            start, stop = i * len(k) // n, (i + 1) * len(k) // n
            stat = np.sum(z[start:stop].sum(0) ** 2) / (stop - start)
            scores.append(
                dict(
                    first=start + 1,
                    last=stop,
                    scalar=stat,
                    tail=chi2.sf(stat, 5),
                    bands=[panel(k[start:stop], m, u[:, :r]) for r in RANKS],
                )
            )
    total = np.sum(z * z)
    return dict(
        spectrum=spec[:37].tolist(),
        scalar=total,
        tail=chi2.sf(total, z.size),
        rows=scores,
    )


def run(long_root, short_root):
    info, tape, digest = neighbor.delivered(long_root)
    first = compare(info, tape)
    del tape
    info, tape, _ = replicate.open_inbox(short_root, 0)
    return dict(
        plan=records.booking.digest(larger.HERE / "SMOOTH_PLAN.md"),
        long_digest=digest,
        short_digest=records.booking.digest(short_root / "manifest.json"),
        alpha=ALPHA,
        long=first,
        short=compare(info, tape),
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
