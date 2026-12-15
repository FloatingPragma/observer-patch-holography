"""Test the instantaneous metric interpretation of a fixed past window."""

import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from . import modular_dial as dial

OUT = Path(__file__).with_suffix(".json")
GAMMA = (1.0, 7 / 6, 5 / 4)
M = 1 / 6
S = log(2)


def chord(gamma, sign, m=M, lookback=S):
    """Integrate each unit geodesic backwards in the supplied vacuum."""

    def ode(_, y):
        t, _, a, b = y
        return a, b, (a * a + b * b) / t, 2 * a * b / t

    sol = solve_ivp(
        ode,
        (0, lookback),
        [m, 0, m * gamma, sign * m * sqrt(gamma**2 - 1)],
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
    )
    if not sol.success:
        raise ArithmeticError(sol.message)
    t, x = sol.y[:2, -1]
    if not 0 < m < t - abs(x) or not t + abs(x) < 1:
        raise ValueError("the pulse preparation must cover the whole window")
    length = sqrt((t - m) ** 2 - x * x)
    a, b = (t - m) / length, x / length
    axes = np.eye(4)
    axes[0, :2] = (a, b)
    axes[1, :2] = (b, a)
    return np.array([(m + t) / 2, x / 2, 0, 0]), length / 2, axes


def channels(frame, bank):
    """Project each of the six launches separately, then forget its label."""
    centre, r, axes = frame
    p, score, root, xroot = bank
    h = r / 2

    def field(s, x=0, axis=1):
        y = centre + s * axes[0] + x * axes[axis]
        return dial.scalar.profiles(y[0], y[1:])

    v0 = field(0)
    v1 = (field(h) - field(-h)) / (2 * h)
    v2 = ((field(h) + field(-h)) / 2 - v0) / h**2
    z = (
        v0[:, None]
        + 1j * r * np.outer(v1, p.x)
        + r * r * np.outer(v2, (1 - 2 * p.x2) / 3)
    )
    changes = [r**2 * abs(z) ** 2 @ (p.mass * score)]
    for k in (1, 2, 3):

        def gradient(s, axis=k):
            return (field(s, h / 2, axis) - field(s, -h / 2, axis)) / h

        g0 = gradient(0)
        g1 = (gradient(h) - gradient(-h)) / (2 * h)
        z = np.outer(g0, root) + 1j * r / 2 * np.outer(g1, xroot)
        changes.append(r**4 / 3 * abs(z) ** 2 @ (p.mass * score))
    # Factors sqrt(5) on arm A cancel the uniform 1/5 probability.
    change = np.array(changes)
    return change[:, :5].sum(axis=1) - change[:, 5]


def detector(level):
    edges = dial.light.partitions(level)
    p = dial.modes(edges)
    cap = 1 + np.ceil(3 * level / (2 * np.pi * edges[:-1]))
    score = dial.entropy_weight(p.n, cap)
    # The derivative of a linear gradient times sech^4(s/2) introduces ix/2.
    y, w = np.polynomial.legendre.leggauss(16)
    x = edges[:-1, None] + np.diff(edges)[:, None] * (1 + y) / 2
    weight = w * x / np.sinh(np.pi * x) ** 2
    b = weight * np.sqrt(1 + x * x)
    return (
        p,
        score,
        b.sum(axis=1) / weight.sum(axis=1),
        (x * b).sum(axis=1) / weight.sum(axis=1),
    )


def experiment(level=4, m=M, lookback=S):
    bank = detector(level)
    frames = [chord(g, sign, m, lookback) for g in GAMMA for sign in (1, -1)]
    readings = np.array([channels(f, bank) for f in frames]).reshape(3, 2, 4)
    even = readings.mean(axis=1)
    ratios = even.sum(axis=1) / even[0].sum()
    residual = float(np.array([29, -81, 52]) @ ratios)
    return dict(
        level=level,
        m=m,
        lookback=lookback,
        gamma=list(GAMMA),
        radii=[r for _, r, _ in frames[::2]],
        max_delay=max(
            float(c[0] + r * axe[0, 0] + abs(c[1] + r * axe[0, 1]))
            for c, r, axe in frames
        ),
        entropy_slopes=readings.tolist(),
        ratios=ratios.tolist(),
        metric_contrast=residual,
        minimum_uniform_error=abs(residual) / 162,
        minimum_error_rest_fixed=abs(residual) / 133,
    )


def report():
    return dict(
        scope="Same prepared waves, three comparisons, two signs, vacuum de Sitter",
        trials=[experiment(j) for j in (2, 4, 6)],
        physical_metric_inferred=False,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
