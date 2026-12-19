"""A balanced dipole contrast, conditional on one fixed linear response plus offsets."""

import json
from math import sqrt
import numpy as np
from scipy.stats import chi2, norm
from . import archive, late, diamond


def weights(x):
    a, b, c = diamond.centered(x).T
    basis = np.column_stack(
        [np.ones(len(x)), a, b, c, a * b, a * c, b * c, a * a - c * c, b * b - c * c]
    )
    h = a * a + b * b + c * c
    coeff, _, rank, values = np.linalg.lstsq(basis, h, rcond=None)
    r = h - basis @ coeff
    pos = np.maximum(0.0, r).sum()
    if rank < 9 or pos < 1e-8 or values[0] / values[-1] > 1e5:
        raise ValueError("unresolved moments")
    w = r / pos
    scale = float(r @ r / (3 * pos))
    err = max(
        abs(w.sum()),
        np.max(abs(w @ x)),
        np.max(abs(x.T @ (w[:, None] * x) - scale * np.eye(3))),
    )
    if err > 1e-9:
        raise ArithmeticError("unbalanced weights")
    return w, scale, float(err)


def mean_square_gap(x, y):
    w, alpha, err = weights(x)
    u = diamond.centered(x)
    v = diamond.centered(y)
    coeff, _, rank, sval = np.linalg.lstsq(u, v, rcond=None)
    if rank != 3:
        raise ValueError("unidentified response")
    estimate = float(np.trace(coeff) / 3)
    se = float(np.sqrt(np.sum(sval**-2) / 3))
    trace_floor = alpha / 4 * max(abs(estimate) - 5 * se, 0.0) ** 2
    radius = sqrt(3 * chi2.isf(2 * norm.sf(5), 9)) / sval[-1]
    matrix_floor = alpha / 12 * max(np.linalg.norm(coeff) - radius, 0.0) ** 2
    rss = float(np.sum((v - u @ coeff) ** 2) / 3)
    df = 3 * (len(x) - 4)
    return dict(
        n=len(w),
        positive=int((w > 0).sum()),
        alpha=alpha,
        error=err,
        predicted=alpha / 4,
        estimate=estimate,
        se=se,
        min_singular=float(sval[-1]),
        trace_floor=trace_floor,
        norm=float(np.linalg.norm(coeff)),
        radius=float(radius),
        matrix_floor=float(matrix_floor),
        residual=dict(
            value=rss, df=df, tail=float(min(chi2.cdf(rss, df), chi2.sf(rss, df)))
        ),
    )


def report():
    booked = late.report()
    starts = {}
    for key in booked["starts"]:
        with np.load(late.ROOT / (key + ".npz")) as f:
            starts[key] = mean_square_gap(f["signal"], f["meters"])
    return dict(
        plan=archive.digest(archive.HERE / "BALANCE_PLAN.md"),
        records=booked["archive"],
        starts=starts,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
