"""Infer a drift coefficient at one home under the specified Arc instruments."""

import numpy as np
from scipy.stats import t as student

from ...geometry import chart


def intervals(x, y, risk):
    """Invert the two-sided Student statistic for x - h*y on the full real line."""
    if len(x) != len(y) or not 0 < risk < 1:
        raise ValueError("paired projections and a risk in (0,1) required")
    if len(x) < 2:
        return [[None, None]]
    critical = student.isf(risk / 2, len(x) - 1)
    # Test (mean x - h mean y)^2 <= critical^2 var(x - h y) / n.
    u, v = np.mean(x), np.mean(y)
    xx, xy, yy = np.cov(x, y)[[0, 0, 1], [0, 1, 1]] * (critical**2 / len(x))
    a, b, c = v*v - yy, xy - u*v, u*u - xx
    return quadratic(a, b, c)


def quadratic(a, b, c):
    """All real intervals satisfying a z^2 + 2 b z + c <= 0."""
    if a == 0:
        if b == 0:
            return [[None, None]] if c <= 0 else []
        root = float(-c / (2*b))
        return [[None, root]] if b > 0 else [[root, None]]
    disc = b*b - a*c
    if disc < 0:
        return [[None, None]] if a < 0 else []
    q = -b - np.copysign(np.sqrt(disc), b)
    left, right = sorted((float(q/a), float(c/q if q else -b/a)))
    if a < 0:
        return [[None, left], [right, None]]
    return [[left, right]]


def project(rate, change, loading):
    """The previous rate fixes the signs. The current rate is a noisy regressor."""
    u, scale, vt = np.linalg.svd(loading, full_matrices=False)
    keep = scale > 1e-10
    motion = rate @ vt[keep].T
    positions = (change @ u[:, keep]) / scale[keep]
    sign = np.where(motion[:-1] >= 0, 1., -1.)
    return (positions[1:] * sign).sum(axis=1), (motion[1:] * sign).sum(axis=1)


def estimate(rate, change, loading, risk):
    x, y = project(rate, change, loading)
    return dict(slope=float(x.sum()/y.sum()) if y.sum() else None,
                confidence=intervals(x, y, risk))


def home(surface, corners, tape, risk):
    internal = np.isin(surface.edges, corners).all(axis=1)
    edges = surface.edges[internal]
    signs = ((edges[:, :1] == corners).astype(float) - (edges[:, 1:] == corners))
    loading = signs * np.sqrt(surface.weight[internal, None] / surface.area[corners])
    opening, rate, closing, _ = np.moveaxis(tape["rate"][:, corners], -1, 0)
    change = tape["close"][:, internal] - (tape["lo"][:, internal] + tape["hi"][:, internal]) / 2
    return dict(side=estimate(rate, change, loading, risk),
                pin=estimate(rate, closing - opening, np.eye(3), risk))


def pair(faces, tape, risk):
    surface = chart(faces)
    return [dict(home=i, **home(surface, np.asarray(faces[i]), tape, risk))
            for i in (0, len(faces) - 1)]
