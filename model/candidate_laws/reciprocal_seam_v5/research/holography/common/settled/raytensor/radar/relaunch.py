"""Simulate the two actual launch events in a single anisotropic control metric.

Synthetic only. Neither the source counts nor a prescribed radar displacement
is supplied to either geodesic integrator.
"""

from math import pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from .finite import WORDS
from .record import ETA, P


def trajectory(position, tangent, axes, stop, drive):
    """The first transported vector is the velocity, the others are axes."""

    def rhs(_, state):
        z = state[:4]
        vectors = state[4:].reshape(-1, 4)
        u = vectors[0]
        dp = ETA @ z / 2 + 2 * drive * (P @ z) * P
        den = 1 + dp @ z / 2
        change = (
            (dp @ u) * vectors
            + np.outer(vectors @ dp, u)
            - np.outer(vectors @ ETA @ u, ETA @ dp)
        ) / den
        return np.r_[u, change.ravel()]

    sol = solve_ivp(
        rhs,
        (0, stop),
        np.r_[position, tangent, axes.ravel()],
        rtol=5e-14,
        atol=5e-16,
        method="DOP853",
        dense_output=True,
    )
    assert sol.success
    return sol.sol


def null_leg(origin, path, sign, start, stop):
    """Use the two roots on distinct null cones, forward or in reverse."""

    def gap(t):
        diff = path(t)[:4] - origin[:4]
        return diff[0] - sign * np.linalg.norm(diff[1:])

    return brentq(gap, start, stop, xtol=1e-18, rtol=1e-15)


def survey(x, drive):
    end = 2 * x
    central = trajectory(np.zeros(4), np.eye(4)[0], np.eye(4)[1:], end, drive)
    values = []
    for i in range(3):
        mirrors = {}
        for name, a, speed in (("a", 0.0, 1 / 5), ("b", x / 10, 3 / 7)):
            world = central(a)
            axis = world[8:].reshape(3, 4)[i]
            velocity = (world[4:8] + speed * axis) / sqrt(1 - speed**2)
            mirrors[name] = (
                a,
                trajectory(world[:4], velocity, np.empty(0), end, drive),
            )
        final = []
        for word in WORDS:
            date = 0.6 * x
            for op in word:
                sign = -1 if op.isupper() else 1
                launch, moving = mirrors[op.lower()]
                assert date > launch
                event = null_leg(central(date), moving, sign, 0, end)
                date = null_leg(moving(event), central, sign, launch, end)
            final.append(date)
        values.append((final[0] - final[1]) / x**3)
    return np.array(values)


def contrast(values):
    x, y, z = values
    return (x + y - 2 * z) / z


def trial(x):
    first, second = [survey(x, sign / (756 * pi)) for sign in (1, -1)]
    return {
        "x": x,
        "plus": first.tolist(),
        "minus": second.tolist(),
        "signed": float((contrast(first) - contrast(second)) / 2),
    }
