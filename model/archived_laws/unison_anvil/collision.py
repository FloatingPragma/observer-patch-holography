"""An elastic exit and an exchange of pressure between two home instruments."""

import math
import numpy as np
from ..unison_tally.meters import require


def scatter(P, S, m, E, v):
    # total momentum P, total energy S, signal weight m, body invariant squared E
    # positive exit along v. Upper root is on the receding branch.
    L = P @ v
    B = (S * S - P @ P + m * m - E) / 2
    D = (S - L) * (S + L)
    rad = B * B - D * m * m
    if rad < 0:
        return
    y = (B * L + S * math.sqrt(rad)) / D
    if y <= 0:
        return
    return y


def audit(P, S, m, E, v, t):
    # Convex energy curve, minimum at equality of projected velocities.
    along = float(P @ v)
    cross = P - along * v
    mperp = math.sqrt(E + cross @ cross)
    lo = max(0.0, along * m / (m + mperp))

    def cost(z):
        return math.hypot(m, z) + math.hypot(mperp, along - z) - S

    if t is None:
        require(cost(lo) > 1e-10, "unresolved capture at tangency")
        return
    require(cost(lo) < -1e-10, "unresolved branch")
    hi = S
    for _ in range(70):
        mid = (lo + hi) / 2
        if cost(mid) > 0:
            hi = mid
        else:
            lo = mid
    require(abs((lo + hi) / 2 - t) < 1e-8, "elastic replay")


def exchange(A, B, f, g, u, v, check):
    # Local outward differences. The second body's positive difference
    # points the other way in the contact comparison.
    a, b = A @ u, B @ v
    E = math.sqrt(f + A @ A)
    F = math.sqrt(g + B @ B)
    P = a - b
    T = E + F
    h = 2 * T * (E * P - a * T) / ((T - P) * (T + P))
    w = h * P / T
    A += h * u
    B += h * v
    if check:
        require(
            abs(E + w - math.sqrt(f + A @ A)) < 1e-8
            and abs(F - w - math.sqrt(g + B @ B)) < 1e-8,
            "interhome power",
        )
        # Independent reversal in the frame with zero normal total.
        y = math.atanh(P / T)
        postA = math.sqrt(f + (A @ A) - (A @ u) ** 2) * math.sinh(
            2 * y - math.atanh(a / E)
        )
        postB = math.sqrt(g + (B @ B) - (B @ v) ** 2) * math.sinh(
            -2 * y - math.atanh(b / F)
        )
        require(max(abs(A @ u - postA), abs(B @ v - postB)) < 1e-8, "rest frame")
    return h, w


def axis(arm):
    if arm == "three":
        return np.eye(3)
    if arm == "flat":
        return np.array(
            [
                [1.0, 0.0, 0.0],
                [-0.5, math.sqrt(0.75), 0.0],
                [-0.5, -math.sqrt(0.75), 0.0],
            ]
        )
    raise ValueError(arm)
