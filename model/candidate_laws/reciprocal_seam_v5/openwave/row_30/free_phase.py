"""Test common drift without recording the reference angles or their spacings."""

from math import cos, sqrt

import numpy as np

from . import cross_pitch as cp


def observe(guide, k, knobs, ratio, *, compensate=True):
    """Two parities x repeated settings x stops (1,4,7). Only the source sees knobs."""
    j = np.arange(6) - 3
    moving = np.exp(1j * k * j)
    rest = np.ones(6)
    if compensate:
        # Cell zero cannot reach either receiver through count 7.
        rest[0] = sqrt(1 + 2 * cos(k) + 2 * cos(2 * k))
        moving[0] = -rest[0]
    profiles = moving[:, None] + ratio * rest[:, None] * np.exp(1j * np.array(knobs))
    gauge = np.exp(1j * guide.d * np.tile([0, 1, 1, 0], 3))
    transfer = [guide.matrix(n) @ guide.steps[0].conj().T for n in cp.STOPS[:3]]
    rows = []
    for seat in cp.SEATS:
        x = np.zeros((12, len(knobs)), complex)
        x[seat % 2 :: 2] = profiles * ((-1.0) ** j * gauge[seat % 2 :: 2])[:, None]
        x /= np.linalg.norm(x, axis=0)
        rows.append(np.abs(np.column_stack([t[seat] @ x for t in transfer])) ** 2)
    return np.array(rows)


def check(rates, n, eps=1e-9):
    """Infer sign and an upper bound on absolute sine from three settings alone."""
    x = rates[:, :, 0].mean(axis=0)
    even, odd = rates[:, :, n]
    u, v = (even + odd) / 2, (even - odd) / 2

    def det(a, b):
        da, db = a[1:3] - a[0], b[1:3] - b[0]
        value = da[0] * db[1] - da[1] * db[0]
        error = 2 * eps * (abs(da).sum() + abs(db).sum()) + 8 * eps**2
        return value, error

    den, de = det(u, v)
    sign, se = det(x, v)
    top, te = det(u, x)
    if abs(den) <= de or abs(sign) <= se:
        raise ValueError("Insufficient visibility")
    return np.sign(sign * den), (abs(top) + te) / (abs(den) - de)


def held(rates, n):
    """Predict the mean of the two rates at the fourth setting if drift vanishes."""
    x, u = rates.mean(axis=0)[:, [0, n]].T
    return u[0] + (x[3] - x[0]) * (u[1] - u[0]) / (x[1] - x[0])
