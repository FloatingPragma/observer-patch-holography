"""Test the combined wave recurrence against receiver 0's electric measurements."""

import json

import numpy as np
from scipy.linalg import eigh, solveh_banded
from scipy.stats import norm

from ..cycles import paths, prices
from ..rest import one
from . import ball, sources, volume

HERE = volume.HERE
BANK = np.arange(21) / 200
CUTOFF = norm.isf(0.01 / (2 * 17 * len(BANK)))


def temporal(driving, a):
    """Constrained inverse of the Gram of the banded operator [1, a, 1]."""
    n = len(driving)
    ab = np.broadcast_to(np.array([2 + a * a, 2 * a, 1.0])[:, None], (3, n))
    v, u = solveh_banded(ab, np.column_stack([driving, np.ones(n)]), lower=True).T
    return v - u * (v.sum() / u.sum())


def polynomial(y, df, left, rho, reference):
    drive = df @ left
    weights = np.column_stack(
        [temporal(v, reference * r - 2) for v, r in zip(drive.T, rho, strict=True)]
    )
    W = weights @ left.T
    U = (weights * rho) @ left.T
    P = np.zeros_like(y)
    P[2:] += W
    P[1:-1] -= 2 * W
    P[:-2] += W
    Q = np.zeros_like(y)
    Q[1:-1] = U
    # Estimate A + gain * B. Compute its noise from the original independent
    # electric errors, allowing nonorthogonal left modes and adjacent overlap.
    A = (P * y).sum() - (W * df).sum()
    B = (Q * y).sum()
    var = 3 * np.array([(P * P).sum(), 2 * (P * Q).sum(), (Q * Q).sum()])
    poly = np.array([A * A, 2 * A * B, B * B]) - CUTOFF**2 * var
    return dict(
        reference=reference, mean=[A, B], variance=var.tolist(), poly=poly.tolist()
    )


def accepted(rows):
    """Intersect quadratic sublevel sets. Retain equality at isolated roots."""
    c = np.array([r["poly"] for r in rows])
    c /= np.maximum(np.abs(c).max(axis=1, keepdims=True), 1e-250)
    # Compactify to x = gain / (1 + gain). Expand (1-x)^2 times each polynomial.
    a, b, d = c.T
    compact = np.column_stack([a, b - 2 * a, a - b + d])
    edges = {0.0, 1.0}
    for coeff in compact:
        for root in np.roots(coeff[::-1]):
            if abs(root.imag) < 1e-8 and 0 < root.real < 1:
                edges.add(float(root.real))

    def ok(t):
        return np.max(compact @ [1, t, t * t]) <= 1e-10

    def expand(t):
        return None if t == 1 else t / (1 - t)

    spans = []

    def add(lo, hi):
        if spans and spans[-1][1] == lo:
            spans[-1][1] = hi
        else:
            spans.append([lo, hi])

    grid = sorted(edges)
    for lo, hi in zip(grid[:-1], grid[1:], strict=True):
        if ok((lo + hi) / 2):
            add(lo, hi)
        elif ok(lo):
            add(lo, lo)
    return [[expand(start), expand(r)] for start, r in spans]


def decode(info, tape):
    M, N, C, _, _ = ball.fan(info)
    mesh, _, _, old, _, new = paths.arrangements(info, tape["lab"])
    f = new - old
    y, _ = prices.instruments(tape)
    rho, V = eigh(C.T @ N @ C, M)
    rho = rho[1:]
    left = N @ C @ V[:, 1:]
    left /= np.linalg.norm(left, axis=0)
    np.testing.assert_allclose(
        (N @ C @ np.linalg.solve(M, C.T)) @ left, left * rho, atol=1e-12
    )
    # y[0] reads cut 1. First acceleration is between cuts 1, 2 and 3.
    df = np.diff(f[1:], axis=0)
    rows = [polynomial(y, df, left, rho, g) for g in BANK]
    return dict(intervals=accepted(rows), contrasts=rows)


def run():
    root = HERE / "fresh"
    if volume.records.booking.digest(root / "manifest.json") != sources.FRESH:
        raise ValueError("changed fresh records")
    cases = json.loads((root / "manifest.json").read_bytes())["cases"]
    result = {k: decode(*volume.inbox(k, pin, root)) for k, pin in cases.items()}
    result[one.KEY] = decode(*one.load(one.KEY, 0)[:2])
    return dict(cutoff=CUTOFF, cases=result)


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
