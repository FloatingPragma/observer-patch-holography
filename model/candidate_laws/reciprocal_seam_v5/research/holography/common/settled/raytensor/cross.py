"""Independent metric check of the 4D first variation in COMPLETION.md.

The affine coordinates are Y=(t,x1,x2,x3) on X=(Y,s), s>0. All inputs
are dimensionless chart labels. The observer comparisons conditional on this
identification are mathematical controls, not additional archived readings.
"""

import json
from itertools import combinations
from math import pi, sqrt

import numpy as np

from . import region

ETA = np.diag([-1.0, 1.0, 1.0, 1.0])
ALPHAS = (0.0, 1.0, 1 / (3 * pi))
RAY = (0.6, 0.8, 0.0)
MIX = (0.0, 0.0, 0.0)
SHARED = (0.0, 0.5, 0.5)
REVERSED = (4 / 7, -4 / 7, 0.0)
# Receiver tilt, intrinsic point, sign means.
CASES = (
    ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), RAY),
    ((0.75, 0.0, 0.0), SHARED, RAY),
    ((-0.75, 0.0, 0.0), SHARED, RAY),
    (REVERSED, (0.3, -0.25, 0.4), RAY),
    (REVERSED, (0.3, -0.25, 0.4), MIX),
    ((0.0, -0.75, 0.0), (0.6, 0.15, -0.4), (0.4, 0.2, 0.3)),
)


def graph(y):
    s = np.sqrt(1 - y @ ETA @ y)
    ds = -ETA @ y / s
    g = ETA + np.outer(ds, ds)
    return s, ds, g


def metric(y, p, alpha, epsilon, offset=0.0):
    """Read the proposed metric directly, including the symmetric half-sum."""
    s, ds, g = graph(y)
    b = p @ y
    one = np.outer(ds, 2 * b * p)
    k = (offset - b**2 / 7) * s * g + (1 - alpha) * (one + one.T) / 14
    return g + 2 * epsilon * k


def einstein(field, y, step):
    """Compute G+3g from 33 metric samples, without using a gauge decomposition."""
    basis = step * np.eye(4)
    g = field(y)
    d = np.empty((4, 4, 4), dtype=g.dtype)
    dd = np.empty((4, 4, 4, 4), dtype=g.dtype)
    for i, h in enumerate(basis):
        plus, minus = field(y + h), field(y - h)
        d[i] = (plus - minus) / (2 * step)
        dd[i, i] = (plus - 2 * g + minus) / step**2
    for i, j in combinations(range(4), 2):
        h, l = basis[[i, j]]
        dd[i, j] = dd[j, i] = (
            field(y + h + l) - field(y + h - l) - field(y - h + l) + field(y - h - l)
        ) / (4 * step**2)
    inv = np.linalg.inv(g)
    # Lowered connection H_ijk = g_ka Gamma^a_ij and its partial derivatives.
    h = (d + d.swapaxes(0, 1) - d.transpose(1, 2, 0)) / 2
    dh = (dd + dd.swapaxes(1, 2) - dd.transpose(0, 2, 3, 1)) / 2
    gamma = np.einsum("ak,ijk->aij", inv, h)
    dgamma = np.einsum("ak,bijk->baij", inv, dh - np.einsum("bkm,mij->bijk", d, gamma))
    ric = (
        np.einsum("aaij->ij", dgamma)
        - np.einsum("jaia->ij", dgamma)
        + np.einsum("aal,lij->ij", gamma, gamma)
        - np.einsum("ajl,lia->ij", gamma, gamma)
    )
    return ric + (3 - np.trace(inv @ ric) / 2) * g


def linearized(y, p, alpha, offset=0.0, step=0.002):
    # Complex step in the perturbation only. Cancel second-order coordinate error.
    eps = 1e-20

    def field(z):
        return metric(z, p, alpha, 1j * eps, offset)

    rough = einstein(field, y, step)
    fine = einstein(field, y, step / 2)
    result = (4 * fine - rough) / 3
    return result.real, result.imag / eps


def gauge(y, p, alpha, offset=0.0):
    """Half the coordinate Lie derivative, including the optional constant offset."""

    def vector(z):
        _, ds, g = graph(z)
        return ((1 - alpha) * (p @ z) ** 2 / 7 - offset) * np.linalg.solve(g, ds)

    steps = 1j * 1e-20 * np.eye(4)
    v = vector(y)
    dv = np.array([vector(y + h).imag for h in steps]) / 1e-20
    g = graph(y)[2]
    dg = np.array([graph(y + h)[2].imag for h in steps]) / 1e-20
    return (np.einsum("a,aij->ij", v, dg) + dv @ g + g @ dv.T) / 2


def event(w, v, u):
    w, v, u = map(np.asarray, (w, v, u))
    gamma = sqrt(1 + w @ w)
    m = np.eye(3) + np.outer(w, w) / (1 + gamma)
    y = np.r_[w @ v, m @ v]
    return y, np.r_[1.0, u], np.r_[gamma, w], w + m @ u


def radial_control(alpha):
    """A matched pair of radial timelike directions at the same displaced event."""
    y, p, n, _ = event((0.0, 0.0, 0.0), SHARED, RAY)
    _, _, g = graph(y)
    radial = np.r_[0.0, SHARED]
    # Half metric variation. The difference cancels every scalar times g.
    k = (metric(y, p, alpha, 1) - g) / 2
    a, b = 1.25 * n + 0.75 * radial, 1.25 * n - 0.75 * radial
    assert abs(a @ g @ a + 1) + abs(b @ g @ b + 1) < 1e-13
    return float(a @ k @ a - b @ k @ b)


def timer_control(alpha):
    """Proper-duration variation relative to alpha=1 along a fixed, matched path.

    Hold the shared chart position v and run T from 0 to asinh(1/2). The
    stationary timer starts in ker(ds) but leaves it. The endpoints and the
    worldline must be identified independently for this to test the response.
    """
    nodes, weights = np.polynomial.legendre.leggauss(12)
    half = np.arcsinh(0.5) / 2
    lapse = sqrt(0.5)
    p = np.r_[1.0, RAY]
    eps = 1e-20

    def rate(point, tangent, value):
        g = metric(point, p, value, 1j * eps)
        return np.sqrt(-tangent @ g @ tangent).imag / eps

    difference = 0.0
    for t, weight in zip(half * (1 + nodes), weights, strict=True):
        y = np.r_[lapse * np.sinh(t), SHARED]
        assert graph(y)[0] < 1
        velocity = np.array([lapse * np.cosh(t), 0.0, 0.0, 0.0])

        difference += weight * (rate(y, velocity, alpha) - rate(y, velocity, 1.0))
    return float(half * difference)


def run():
    errors = {
        name: 0.0 for name in ("background", "components", "normal", "gauge", "ker_ds")
    }
    count = 0

    def record(name, residual):
        errors[name] = max(errors[name], float(np.max(abs(residual))))

    for w, v, u in CASES:
        y, p, n, b = event(w, v, u)
        s, ds, g = graph(y)
        tangent = np.vstack([np.eye(4), ds])
        t = tangent.T @ region.response(np.r_[y, s], np.r_[p, 0.0]) @ tangent
        proj = np.eye(4)
        if ds @ ds:
            proj -= np.outer(ds, ds) / (ds @ ds)
        assert abs(ds @ n) < 1e-12
        for alpha in ALPHAS:
            for offset in (0.0, (b @ b) / 42):
                count += 1
                bg, variation = linearized(y, p, alpha, offset)
                record("background", bg)
                record("components", variation - (4 * alpha / 7) * t)
                record(
                    "normal",
                    n @ variation @ n - 4 * alpha / 7 * s * (b @ b - 6 * (p @ y) ** 2),
                )
                k = (metric(y, p, alpha, 1, offset) - g) / 2
                record(
                    "gauge",
                    k + alpha * s * (p @ y) ** 2 * g / 7 - gauge(y, p, alpha, offset),
                )
                record(
                    "ker_ds", proj @ (k - (offset - (p @ y) ** 2 / 7) * s * g) @ proj
                )
    assert max(errors.values()) < 2e-7
    return {
        "cases": count,
        "max_abs_error": errors,
        "alphas": ALPHAS,
        "radial_differences": [radial_control(a) for a in ALPHAS],
        "duration_differences": [timer_control(a) for a in ALPHAS],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
