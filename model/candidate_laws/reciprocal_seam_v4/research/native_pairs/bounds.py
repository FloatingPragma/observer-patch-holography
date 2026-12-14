"""High precision checks of the long holds and the shortest unit translations."""

from itertools import product

import mpmath as mp
import numpy as np

from . import clocks, frequency, order

SIGNS = (-1,)+(1,)*13
THREE_MOVES = tuple(zip(SIGNS, (1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, -1), strict=True))


def prices(f):
    g = mp.pi/4
    a = mp.mpf(6*f+9)/216
    return g+a-mp.sqrt(g*g+a*a), g+a+mp.sqrt(g*g+a*a)


def velocity_error(slots, m):
    cert = order.certificate(slots)
    k = sum(a*mp.cos(i*m) for i, a in cert["curvature"].items())
    x = cert["ticks"]*m
    return x*k/(cert["length"]**2*mp.sin(x))-1


def scalar(slots, m, p):
    """Multiply the two travelling components directly, retaining the complex phase."""
    a, b = 1, 0
    for s, v in slots:
        a, b = a*mp.exp(-1j*s*m), b*mp.exp(1j*s*m)
        c, d = mp.cos(v*p), mp.sin(v*p)
        a, b = c*a+d*b, c*b-d*a
    return mp.acos(a.real), abs(b)**2


def check(f):
    """An independent sine quotient at high precision, without powering a long matrix."""
    with mp.workdps(55):
        m, high = prices(f)
        p = mp.mpf(1)/36
        angles = []
        for slots, dial, skip in ((order.ONE, 2*mp.pi/3, 1),
                                  (order.ONE, p, clocks.SPACING), (order.SEVEN, p, 4)):
            e, gain = scalar(slots, m, dial)
            times = [skip*t for t in frequency.TIMES]
            true = np.array([float(gain*(mp.sin(t*e)/mp.sin(e))**2) for t in times])
            if skip == 1:
                rates, _ = frequency.launches(f)
            elif skip == clocks.SPACING:
                rates = clocks.impulse(f)
            else:
                rates = order.pulse(f, slots, times)
            shift = float(np.max(abs(rates-np.column_stack((true, np.ones_like(true))))))
            cert = order.certificate(slots)
            relative = velocity_error(slots, m)
            ideal = mp.sqrt((cert["ticks"]*m)**2+(cert["length"]*dial)**2)
            angles.append(dict(spacing=skip, angle=float(e), error=shift,
                               continuous=float(ideal), bias=float(relative)))
        return dict(field=f, low=float(m), high=float(high), comparisons=angles)


def words():
    """With a unique reversal, rotate it to the start. Join the two seven-shift halves."""
    half = np.array(list(product((-1, 0, 1), repeat=7)), dtype=int)
    total = half.sum(axis=1)
    times = np.cumsum(SIGNS)
    r = np.tril(times[:, None]-times)
    q = r*(12-r)
    for k in range(-6, 8):
        a, b = half[total == k], half[total == 1-k]
        # Include the diagonal halves and every cross term once.
        left = np.sum((a @ q[:7, :7])*a, axis=1)
        right = np.sum((b @ q[7:, 7:])*b, axis=1)
        pairs = left[:, None]+right[None, :]+a @ q[7:, :7].T @ b.T
        for i, j in np.argwhere(pairs == 12):
            yield tuple(zip(SIGNS, map(int, np.r_[a[i], b[j]]), strict=True))


def shortest():
    """Two independent checks for every putative improvement at zero bias."""
    with mp.workdps(45):
        m, high = prices(0)
        baseline = abs(velocity_error(order.ONE, m))
        count, wins, examples = 0, [], []
        gaps = []
        for slots in words():
            # The moment from pairs of changes avoids enumerating all sign histories.
            length = sum(s for s, _ in slots)
            k = mp.mpf(sum(v*v for _, v in slots))*mp.cos(length*m)
            for i, (_, v) in enumerate(slots):
                for j, (_, w) in enumerate(slots[:i]):
                    if v*w:
                        r = sum(s for s, _ in slots[j+1:i+1])
                        k += 2*v*w*mp.cos((length-2*r)*m)
            count += 1
            error = abs(length*m*k/mp.sin(length*m)-1)
            gaps.append(float(abs(error-baseline)))
            if error >= baseline:
                continue
            e, _ = scalar(slots, high, 2*mp.pi/7)
            wins.append(float(e))
            if e >= length*m:
                examples.append(slots)
        return dict(schedules=count, better=len(wins), comparator_gap=min(gaps),
                    largest_witness=max(wins), intended=float(12*m), surviving=examples)
