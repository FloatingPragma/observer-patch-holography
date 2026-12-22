"""Numerical lower bounds for the whole frequency profile at fixed count rates."""

import numpy as np
from . import infer


def enclose(data, rates, axis, solution, levels=10):
    # For p=a+v dot r(t), |v|<=1/2, |p'|<=t/2 and |p''|<=t^2/2.
    # This bounds interpolation of any one effect pair, even when the
    # minimizer changes from endpoint to endpoint.
    ages = data[:, 2 if axis == "ready" else 1].astype(float)
    curvature = 1.5 * np.mean(ages**2)
    table = infer.statistics(data, rates, axis)
    edges = infer.waves(512)
    left, right = edges[:-1], edges[1:]
    upper = solution["error"]
    best = solution["angle"]
    for i in range(levels):
        points, indices = np.unique(np.r_[left, right], return_inverse=True)
        loss, effects, gaps = infer.fit_grid(table, points, 100 + 45 * i)
        k = int(loss.argmin())
        if loss[k] < upper:
            upper = float(loss[k])
            best = float(points[k])
        a, b = np.split((loss - gaps)[indices], 2)
        lower = np.minimum(a, b) - curvature * (right - left) ** 2 / 8
        live = lower <= upper + 1e-12
        if not live.any():
            raise ArithmeticError("No spectral cell survived its lower bound")
        left, right = left[live], right[live]
        if i + 1 < levels:
            mid = (left + right) / 2
            left, right = np.r_[left, mid], np.r_[mid, right]
    return dict(
        angle=best,
        span=[float(left.min()), float(right.max())],
        residual=float(max(0, upper - lower.min())),
        loss=upper,
        cells=len(left),
    )


def by_price(data, theta):
    # Secondary question. Predict the stop using an external angular rate.
    # Fit the detector on training tags only, precisely as for the clocks.
    test = np.arange(len(data)) // 2 % 4 == 3
    rates = infer.estimate(data[~test])
    table = infer.statistics(data[~test], rates, "ready")
    loss, effects, gaps = infer.fit_grid(table, np.array([theta]), 500)
    spec = dict(angle=theta, coefficients=effects[0].tolist())
    y = data[test]
    p = 0.99 * infer.probabilities(y, rates, "ready", spec) + 0.005
    log = np.log(np.where(y[:, 3], p, 1 - p))
    return dict(
        error=float(loss[0]),
        gap=float(gaps[0]),
        scores=[float(log[y[:, 0] == sign].sum()) for sign in (1, -1)],
    )
