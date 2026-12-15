"""Verify the centred arm-information scalar using only calibrated terminal rates."""

import json
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx

from . import source_metric
from . import spot_bounds as sb
from .spot_bounds import Jet

OUT = Path(__file__).with_suffix(".json")


def read():
    return json.loads(source_metric.OUT.read_text(), parse_float=str)


def outer(a, b):
    return a[:, :, None] * b[:, None, :]


def frame(p, g, h, rates):
    """Condition with any fixed nonsingular basis; do not differentiate the frame."""
    mid, diff = rates.mean(0), 6 * (rates[1] - rates[0])
    score = diff[0] / mid[0]
    a = (np.array(g, float) @ (diff - mid * score)) / mid[0]
    v = np.linalg.inv(np.linalg.cholesky((a * mid[0]) @ a.T))
    assert arb_mat(v.tolist()).det().abs_lower() > 0
    z = np.array([[arb(x) for x in row] for row in v])
    h = np.moveaxis(z @ np.moveaxis(h, -1, 0) @ z.T, 0, -1)
    a = v @ a
    g = z @ g
    dp = g.astype(float) @ mid
    k = (
        h.astype(float) @ (diff - mid * score)
        - (a[:, None, :] * dp[None, :, :] + dp[:, None, :] * a[None, :, :]) / 2
    ) / mid[0]
    connection = (
        (a * mid[0]) @ k.reshape(9, -1).T
        - dp @ (a[:, None, :] * a[None, :, :]).reshape(9, -1).T / 2
    ).T.reshape(3, 3, 3)
    connection = (connection + connection.swapaxes(0, 1)) / 2
    h -= np.array([arb(v) for v in connection.flat]).reshape(3, 3, 3) @ g
    return np.vstack([p, g, h.reshape(9, 14)])


def curvature(data, entry, eps, gain_error="0"):
    vals = np.array(entry["frequencies"])
    rates = np.array([arb(str(v), eps) for v in vals.flat]).reshape(vals.shape)
    assert all(v > 0 for v in rates.flat)
    weights = frame(*sb.filters(data, gain_error), rates.astype(float))
    lo, hi = weights @ rates
    mid, diff = (lo + hi) / 2, (hi - lo) * 6

    def jet(x, d):
        return np.array(
            [Jet(m, v) for m, v in zip(x.flat, d.flat, strict=True)]
        ).reshape(x.shape)

    p0, dp0, h0 = mid[0], mid[1:4].T, mid[4:].T.reshape(-1, 3, 3)
    score = diff[0] / p0
    da = (diff[1:4].T - dp0 * score[:, None]) / p0[:, None]
    k = (
        diff[4:].T.reshape(-1, 3, 3)
        - h0 * score[:, None, None]
        - (outer(da, dp0) + outer(dp0, da)) / 2
    ) / p0[:, None, None]
    h = h0 - outer(dp0, dp0) / (p0[:, None, None] * 2)
    p = jet(p0, diff[0])
    dp = jet(dp0, diff[1:4].T)
    a = jet(da, -2 * score[:, None] * da)
    b = jet(k, -2 * score[:, None, None] * k - outer(da, da))
    hess = jet(h, p0[:, None, None] * k + score[:, None, None] * h)
    metric = a.T @ (p[:, None] * a)
    inv, det = sb.inverse(metric)
    half = Jet(arb(1) / 2, arb(0))

    def cross(x, y):
        return (sb.minors(metric, x, y) + sb.minors(metric, y, x)).sum() * half

    def tensor(u, v):
        return (u.T @ v.reshape(len(p), 9)).reshape(3, 3, 3)

    t = tensor(dp, outer(a, a))
    gamma = tensor(p[:, None] * a, b) - t * half
    lifted = (inv @ gamma.reshape(3, 9)).reshape(3, 3, 3)
    total = p @ sb.minors(metric, b, b)
    total -= cross(hess, outer(a, a))
    total -= sb.minors(metric, gamma, lifted).sum()
    return total / (det * half), det


def report():
    data = read()
    eps = "2e-10"
    gain_error = "1e-8"
    cases = []
    with ctx.workprec(128):
        limits = [
            (4, 0, 260, 735),
            (4, 6, 860, 1740),
            (5, 0, 4150, 4410),
            (5, 3, 5010, 5290),
        ]
        for entry, (tag, j, lo, hi) in zip(data["panels"], limits, strict=True):
            assert (entry["tag"], entry["initial_GH"]) == (tag, j)
            q, det = curvature(data, entry, eps, gain_error)
            assert arb(".999") < det.x < arb("1.001")
            cases.append(
                dict(tag=tag, initial_GH=j, rank=3, derivative=sb.bound(q.d, [lo, hi]))
            )
    return dict(
        scope="Sufficient bounds on source information at zero label separation after rescaling.",
        source=source_metric.OUT.name,
        manifest_sha256=data["manifest_sha256"],
        terminal_cut=data["frequency_cut"],
        gain_abs_error=gain_error,
        frequency_abs_error=eps,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
