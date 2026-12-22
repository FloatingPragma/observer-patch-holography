"""Lower bounds on memory in an affine forced realization of the low harmonics."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import qr, solve_triangular
from scipy.stats import chi2

from . import read
from .. import records

ALPHA = 0.01 / 70
LENGTHS = (4, 8, 16, 32, 64)
SPACES = ((0, 3), (3, 8), (8, 11), (11, 15))


def rank_test(rows, nuisance):
    # Remove every affine dependence on the observed inputs, shared by blocks.
    u, s, _ = np.linalg.svd(nuisance, full_matrices=False)
    index = int(np.sum(s > 1e-10 * s[0]))
    u = u[:, :index]
    err = np.linalg.norm(nuisance - u @ (u.T @ nuisance))
    if err > 1e-9:
        raise ArithmeticError("input projection")
    n = len(rows) - index
    out = dict(block_rows=len(rows), removed=index, remaining=n, columns=rows.shape[1])
    if n == 0:
        return dict(**out, lower=0, checks=[])
    residual = rows - u @ (u.T @ rows)
    size = min(n, rows.shape[1])
    singular = np.linalg.svd(residual, compute_uv=False)[:size]
    powers = np.cumsum(singular[::-1] ** 2)[::-1]
    # Project off the true left space if it is in the smaller dimension,
    # otherwise off the true right space. Both give conservative bounds.
    df = (size - np.arange(size)) * max(n, rows.shape[1])
    tails = chi2.sf(powers, df)
    passed = np.flatnonzero(tails >= ALPHA)
    lower = int(passed[0]) if len(passed) else size
    checks = [
        dict(d=i, power=powers[i], df=int(df[i]), tail=tails[i])
        for i in range(min(lower + 1, size))
    ]
    return dict(**out, lower=lower, checks=checks)


def extract(data, start, end, scalar):
    y, h, j, cov = data

    def select(t):
        return t[:, start:end]

    C = cov[start:end, start:end]
    if scalar:
        np.testing.assert_allclose(C, C[0, 0] * np.eye(len(C)), atol=1e-12)
        C = C[:1, :1]
    return select(y), select(h), select(j), C


def block(values, length, scalar):
    n = len(values) // length
    b = values[: n * length].reshape(n, length, -1)
    if scalar:
        return b.transpose(2, 0, 1).reshape(-1, length, 1)
    return b


def panel(data, length, scalar):
    y, h, j, cov = data
    y, h, j = (block(values, length, scalar) for values in (y, h, j))
    r = len(cov)
    n = len(y)
    # With affine dependence on all J removed, the opening and the L
    # impulses generate all noiseless Y and H. Whiten before compressing.
    off = np.repeat(
        np.eye(data[0].shape[1] if scalar else 1), len(data[0]) // length, axis=0
    )
    nuisance = np.column_stack((off, j.reshape(n, -1)))
    if n <= nuisance.shape[1]:
        return dict(
            length=length,
            block_rows=n,
            lower=0,
            skip="too few blocks for input columns",
        )
    sqrt = np.linalg.cholesky(cov)
    inv = solve_triangular(sqrt, np.eye(r), lower=True)
    whitened = np.column_stack(
        (y.reshape(n, -1) / np.sqrt(3), (h @ inv.T).reshape(n, -1))
    )
    transform = np.zeros((2 * length, length + 1))
    transform[:length, 0] = 1
    transform[:length, 1:] = np.tril(np.ones((length, length)), -1)
    transform[length:, 1:] = np.eye(length)
    operator = np.kron(transform, np.eye(r))
    operator[: length * r] /= np.sqrt(3)
    operator[length * r :] = np.kron(transform[length:], inv)
    Q = qr(operator, mode="economic")[0]
    return dict(length=length, **rank_test(whitened @ Q, nuisance))


def score(data):
    rows = []
    for scalar, bands in [(False, [(0, r) for r in read.RANKS]), (True, SPACES)]:
        for start, end in bands:
            sub = extract(data, start, end, scalar)
            panels = [panel(sub, length, scalar) for length in LENGTHS]
            rows.append(
                dict(
                    scalar=scalar,
                    modes=[start + 1, end],
                    panels=panels,
                    lower=max(p["lower"] for p in panels),
                )
            )
    return rows


def run(long_root, short_root):
    out = dict(plan=records.booking.digest(read.HERE / "ORDER_PLAN.md"), alpha=ALPHA)
    for key, root in (("long", long_root), ("short", short_root)):
        digest, (y, h, j, _, _, _, cov) = read.load(root, key)
        out[key + "_digest"] = digest
        out[key] = score((y[31:], h[31:], j[31:], cov))
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
