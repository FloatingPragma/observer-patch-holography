"""Interval test for disclosing a fixed channel of the GH preparation lottery."""

import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from . import source_bounds as src
from . import spot_bounds as sb
from .spot_bounds import Jet


OUT = Path(__file__).with_suffix(".json")


def central(data, entry, eps, gain_error="0"):
    # Use one local spatial frame for both channels and all source settings.
    raw = np.array(entry["frequencies"])
    rates = np.array([arb(str(v), eps) for v in raw.flat]).reshape(raw.shape)
    weights = src.frame(*sb.filters(data, gain_error), rates.astype(float))
    lo, hi = weights @ rates
    # The two stored positions on the GH dial use w = 1/3, 1.
    return (3 * lo - hi) / 2, hi


def joint(same, different, a, b):
    # w = 2/3 + 4t, with t the change of post-DG calibration s.
    x, y = same * a, different * b
    z = (x + 2 * y) / 3
    d = 4 * (y - x)
    return np.array([Jet(p, q) for p, q in zip(z.flat, d.flat, strict=True)]).reshape(
        z.shape
    )


def curvature(same, different, a, b):
    """Signed Gauss formula for disclosed minus pooled information."""
    positive = joint(same, different, a, b)
    negative = joint(same, different, 1 - a, 1 - b)
    pooled = joint(same, different, 1, 1)
    v = np.hstack([positive, negative, pooled])
    p, d, h = v[0], v[1:4].T, v[4:].T.reshape(-1, 3, 3)
    assert all(y.x > 0 for y in p)
    # Factor out the variance of the label-conditioned s means at t=0.
    prob = (a + 2 * b) / 3
    norm = ((b - a) / 18) ** 2 / (prob * (1 - prob))
    n = same.shape[1]
    signs = np.array([Jet(arb(i) / norm, arb(0)) for i in [1] * (2 * n) + [-1] * n])
    weighted = signs[:, None] * (d / p[:, None])
    metric = d.T @ weighted
    dual, det = sb.inverse(metric)
    half = Jet(arb(1) / 2, arb(0))
    H = h - src.outer(d / p[:, None], d) * half
    gamma = (weighted.T @ H.reshape(-1, 9)).reshape(3, 3, 3)
    lifted = (dual @ gamma.reshape(3, 9)).reshape(3, 3, 3)
    total = (signs / p) @ sb.minors(metric, H, H)
    total -= sb.minors(metric, gamma, lifted).sum()
    return total / (det * half), det


def reduced(same, different, a, b):
    """Cancel common terms at each position before enclosing any small differences."""
    pooled = joint(same, different, 1, 1)
    positive = joint(same, different, a, b)
    p, dp = pooled[0], pooled[1:4].T
    h = pooled[4:].T.reshape(-1, 3, 3)
    f = positive[0] / p
    assert all(0 < z.x < 1 for z in f)
    half = Jet(arb(1) / 2, arb(0))
    prob = (a + 2 * b) / 3
    c0 = (b - a) / 18
    c = Jet(c0, -(b - a) / 3)
    denom = f - f * f
    weights = np.full(f.shape, c * c) / denom * Jet(prob * (1 - prob) / c0**2, arb(0))
    bend = (f - half) * c / denom

    # The unconditional position frequencies are affine in s.
    q = np.array([Jet(y.d, arb(0)) for y in pooled.flat]).reshape(pooled.shape)
    r = q[0] / p
    grad = (q[1:4].T - dp * r[:, None]) / p[:, None]
    sq = src.outer(grad, grad)
    k = (
        q[4:].T.reshape(-1, 3, 3)
        - h * r[:, None, None]
        - (src.outer(dp, grad) + src.outer(grad, dp)) * half
    ) / p[:, None, None]
    k = k + bend[:, None, None] * sq
    H = h - src.outer(dp / p[:, None], dp) * half
    mass = p * weights
    metric = grad.T @ (mass[:, None] * grad)
    dual, det = sb.inverse(metric)
    first = (mass[:, None] * grad).T @ k.reshape(-1, 9)
    second = (weights[:, None] * dp).T @ sq.reshape(-1, 9)
    gamma = (first - second * half).reshape(3, 3, 3)
    lifted = (dual @ gamma.reshape(3, 9)).reshape(3, 3, 3)
    total = mass @ sb.minors(metric, k, k)
    total -= (weights @ (sb.minors(metric, H, sq) + sb.minors(metric, sq, H))) * half
    total -= sb.minors(metric, gamma, lifted).sum()
    return total / (det * half), det


def report():
    data = src.read()
    panel = data["panels"][2]
    assert (panel["tag"], panel["initial_GH"], data["frequency_cut"]) == (5, 0, 12)
    assert list(map(float, data["source_rates"])) == [1 / 4, 5 / 12]
    eps, gain = "1e-10", "5e-9"
    with ctx.workprec(128):
        exact = central(data, panel, "0")
        boxes = central(data, panel, eps, gain)
        assert all(z > 0 for y in boxes for z in y[0])
        cases = []
        for a, b, lim, drift in (
            (arb(0), arb(1), [-820, -170], [1100, 1900]),
            (arb(1) / 4, arb(5) / 8, [900, 2040], [3200, 4650]),
        ):
            direct, _ = curvature(*exact, a, b)
            short, _ = reduced(*exact, a, b)
            assert abs(direct.x - short.x) < arb("1e-16") and abs(
                direct.d - short.d
            ) < arb("1e-16")
            scalar, det = reduced(*boxes, a, b)
            assert arb(".99") < det.x < arb("1.04")
            prob = (a + 2 * b) / 3
            log_gain = -12 - 4 * (b - a) * (1 - 2 * prob) / (prob * (1 - prob))
            cases.append(
                dict(
                    given_same=float(a),
                    given_different=float(b),
                    scalar=round(float(direct.x), 6),
                    slope=round(float(direct.d), 6),
                    slope_interval=sb.bound(scalar.d, lim),
                    recalibrated_slope_interval=sb.bound(
                        scalar.d + log_gain * scalar.x, drift
                    ),
                )
            )
    return dict(
        scope="Fixed reports of the preparation lottery on the same terminal positions.",
        source=src.source_metric.OUT.name,
        manifest_sha256=data["manifest_sha256"],
        tag=5,
        initial_GH=0,
        cut=12,
        probability_abs_error=eps,
        gain_abs_error=gain,
        reports=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
