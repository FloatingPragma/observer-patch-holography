"""Linear response of the finite occupied guide to three fields in visit units."""

import numpy as np


def weights(fields, first="A", *, walls=True):
    """Fractional exposure derivatives. Axes in are (h,s,u), visit, site.

    The output has axes visit, edge. Append one visit per site, with no
    incoming boundary signal. The no-wall option is a failure control.
    """
    a = np.asarray(fields, dtype=float)
    if (
        a.ndim != 3
        or a.shape[0] != 3
        or a.shape[1] < 1
        or a.shape[2] < 2
        or first not in ("A", "B")
    ):
        raise ValueError("supply three visit-by-site arrays and A or B")
    if not np.all(np.isfinite(a)):
        raise ValueError("finite variations required")
    n = a.shape[2]
    h, s, u = np.pad(a, ((0, 0), (0, n), (0, 0)))
    left, right = np.zeros((2, len(h) + 1, n + 1))
    for t in range(len(h)):
        left[t + 1, :-1] = left[t, 1:] + h[t] - s[t] + u[t]
        right[t + 1, 1:] = right[t, :-1] + h[t] - s[t] - u[t]
    assert not left[-1].any() and not right[-1].any()
    r = (left + right) / 2
    f = (left - right) / 2
    tau = (r[:, :-1] + r[:, 1:]) / 2
    c = h - np.diff(tau, axis=0)
    gain = (c[:, :-1] + c[:, 1:]) / 2
    if walls:
        gain[:, 0] += (f[:-1, 0] + f[1:, 0]) / 4
        gain[:, -1] -= (f[:-1, -1] + f[1:, -1]) / 4
    start = int(first == "A")
    for t, row in enumerate(gain):
        row[1 - (t + start) % 2 :: 2] = 0
    return gain


def central(channel):
    """Unit total test over the two central sites of an A,B sweep."""
    a = np.zeros((3, 2, 6))
    a[channel, :, 2:4] = 1 / 4
    return a


def steady(channel, *, walls=True):
    """Coefficients in score units for equal left and right steady readings."""
    outer, middle, inner, right, end = 4 * weights(central(channel), walls=walls).sum(
        axis=0
    )
    return np.array([outer + end, middle + right, inner])
