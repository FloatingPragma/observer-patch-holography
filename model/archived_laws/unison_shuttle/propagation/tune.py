"""Invert Gaussian residual power bounds for a fixed real restoring multiplier."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from . import read

SIZES = (1, 4, 16, 64)
X = np.log(2400)


def plan():
    raw = (read.HERE / "TUNE.md").read_bytes()
    return sha256(raw.split(b"<!-- End of fixed comparison -->")[0]).hexdigest()


def intersect(left, right):
    pieces = []
    for a, b in left:
        for c, d in right:
            low = c if a is None else a if c is None else max(a, c)
            high = d if b is None else b if d is None else min(b, d)
            if low is None or high is None or low <= high:
                pieces.append([low, high])
    return pieces


def test_block(size, force, y_next, kernel, cov):
    """One quadratic for all complete, disjoint blocks of this length."""
    n = len(force) // (size + 1)
    if not n or len(kernel) != len(force) - 1 or len(y_next) != len(kernel):
        raise ValueError("incomplete or misaligned comparison")
    t = (size + 1) * np.arange(n)[:, None] + np.arange(size)
    w = np.sin(np.pi * np.arange(1, size + 1) / (size + 1))
    w /= np.linalg.norm(np.diff(w, prepend=0, append=0))
    white = np.linalg.inv(np.linalg.cholesky(cov))
    drift = np.einsum("j,bji->bi", w, np.diff(force, axis=0)[t]) @ white.T
    maps = w[None, :, None, None] * (white @ kernel[t])
    change = np.einsum("bjik,bjk->bi", maps, y_next[t])
    W = 3 * (maps @ maps.swapaxes(2, 3)).sum(axis=1)
    s = float(np.trace(W, axis1=1, axis2=2).sum())
    f = np.linalg.norm(W)
    p = np.linalg.eigvalsh(W).max()
    df = drift.size
    bound = np.array(
        [df + 2 * np.sqrt(df * X) + 2 * X, 0, s + 2 * np.sqrt(X) * f + 2 * X * p]
    )
    score = np.array([np.sum(drift**2), 2 * np.sum(drift * change), np.sum(change**2)])
    return dict(
        size=size,
        blocks=n,
        df=df,
        trace=s,
        frobenius=f,
        peak=p,
        score=score.tolist(),
        bound=bound.tolist(),
        intervals=read.interval(*(score - bound)),
    )


def analyze(data):
    y, force, _, _, q, d, cov = data
    k = read.force_kernel(q[31:-1], d)
    rows = []
    for r in read.RANKS:
        intervals = [[None, None]]
        tests = []
        for n in SIZES:
            out = test_block(n, force[31:, :r], y[32:, :r], k[:, :r, :r], cov[:r, :r])
            intervals = intersect(intervals, out["intervals"])
            tests.append(out)
        rows.append(dict(rank=r, tests=tests, intervals=intervals))
    return rows


def run(first, second):
    report = dict(plan=plan(), alpha=0.01 / 24)
    for key, root in (("long", first), ("short", second)):
        digest, data = read.load(root, key)
        report[key + "_digest"] = digest
        report[key] = analyze(data)
    return report


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
