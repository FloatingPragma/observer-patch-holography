"""Two charged ranks with fixed relative phase on the recorded seven-write order."""

import json
from math import pi
from pathlib import Path

import numpy as np

from . import work_order as w

OUT = Path(__file__).with_suffix(".json")
T = w.PERIOD
G = pi / 4
SPAN = 20
LEFT, RIGHT = w.START, w.END - SPAN


def window(x):
    a = (x - LEFT) / (RIGHT - LEFT)
    return np.sqrt(2 / (RIGHT - LEFT)) * np.sin(pi * a) * ((0 < a) & (a < 1))


def legs(times, b, n):
    h, chi = w.warp(times, b)
    t = times + T * ((n + T - 1 - times) // T)
    x = np.arange(len(times) + 1)
    e = np.minimum(x, len(times) - 1)
    e -= (x > 0) & (t[e - 1] < t[e])
    depth = h[e] + 2 * (t[e] // T)
    gain = np.exp(1j * (chi[e] - (b * (t[e] - n + 0.5) - T * b / 4) * x))
    return depth, gain


def hops(b):
    r = np.hypot(G, b / 2)
    c = np.exp(-0.5j * b) * (np.cos(r) + 0.5j * b * np.sin(r) / r)
    return c, G * np.sin(r) / r


def mode(times, b, d, n):
    """Incoming right leg from the virtual source at x+d, forwards or backwards."""
    depth, gain = legs(times, b, n)
    beta = b * T / 2
    x = np.arange(LEFT + 1, RIGHT)
    a = np.arange(-SPAN - 5, SPAN + 6)
    start = depth[x]
    y = x[:, None] + a
    # Virtual grid columns are offsets *from* x. The padding keeps roll from wrapping at these depths.
    c, s = hops(b)
    phase = np.exp(-0.5j * (G + beta * y))
    sol = np.zeros(y.shape, complex)
    for step in (1, -1):
        u = (a == d) * np.ones_like(sol)
        p = phase if step == 1 else phase.conj()
        for k in range(SPAN + 1):
            lev = start + step * k
            cut = (a > 0) & (a <= SPAN) & (depth[y.clip(0, len(times))] == lev[:, None])
            sol[cut] = u[cut]
            if k == SPAN:
                break
            left = (y - lev[:, None] - (step < 0)) % 2 == 0
            diag = np.where(left == (step == 1), c, c.conjugate())
            z = u * p
            u = p * (
                diag * z
                + 1j
                * step
                * s
                * np.where(left, np.roll(z, -1, axis=1), np.roll(z, 1, axis=1))
            )
    ans = np.zeros((len(times) + 1,) * 2, complex)
    factor = (
        (-1.0) ** x * np.exp(-1j * (2 * G + beta * d) * start) * gain[x] * window(x)
    )
    take = (a > 0) & (a <= SPAN)
    yy = y[:, take]
    ans[x[:, None], yy] = factor[:, None] * gain[yy].conj() * sol[:, take]
    return ans


def visit(v, times, b, n):
    """One native write in the symmetric CL/LC or equal CC sector."""
    x = np.arange(len(times) + 1)
    j = np.flatnonzero(times == n % T)
    out = v.copy()
    on = out[j, j + 1].copy()
    out[j, j + 1] = 0
    for slope, a in ((-b, out), (b, out.T)):
        c, s = hops(slope)
        p = np.exp(-0.5j * slope * x)[:, None]
        a *= p
        left, right = a[j], a[j + 1]
        a[j] = np.exp(-1j * G) * (c * left + 1j * s * right)
        a[j + 1] = np.exp(-1j * G) * (1j * s * left + c.conjugate() * right)
        a *= p
    out[j, j + 1] = np.exp(-1j * b) * on
    return out


def enrolled(times):
    t = times.copy()
    t[: w.START] = t[w.END :] = -1
    return t


def cost(times, b):
    s = hops(b)[1]
    return (
        np.sqrt(2)
        * s
        * sum(
            np.linalg.norm(window(j + 1) - window(j))
            for j in (np.flatnonzero(times == n) for n in range(T))
        )
    )


def maxima(times):
    x = np.arange(LEFT + 1, RIGHT)[:, None]
    gap = np.arange(1, SPAN + 1)
    result = []
    for n in range(T):
        depth, _ = legs(times, 0, n)
        possible = abs(gap - 4) <= abs(depth[x + gap] - depth[x])
        result.append(int(np.max(gap[np.any(possible, axis=0)])))
    return result


def trial(times, b):
    t = enrolled(times)
    p, q = [mode(times, b, d, 0) for d in (2, 4)]
    v = (p + q) / np.sqrt(2)
    control = v * (-1.0) ** np.arange(len(v))[:, None]
    # Mask is fixed from launch amplitudes before any propagation.
    yes = np.imag(np.conj(p) * q) > 1e-12

    def chance(u):
        return round(float(np.sum(abs(u[yes]) ** 2)), 10)

    meter = {"initial": chance(v)}
    for n in range(70):
        v = visit(v, t, b, n)
        control = visit(control, t, b, n)
        if n + 1 == 28:
            meter["observed"] = chance(v)
            for sign, name in ((1, "ideal"), (-1, "reversed_phase")):
                meter[name] = chance((p + np.exp(-1j * sign * 56 * b) * q) / np.sqrt(2))

    return {
        "sweep_error": round(float(cost(times, b)), 10),
        "relative_angle": round(14 * b, 10),
        "layout_bit_at_28": meter,
        "beyond_10_at_70": {
            name: round(float(np.sum(abs(np.triu(a, 11)) ** 2)), 10)
            for name, a in (("coherent", v), ("parity_flip", control))
        },
    }


def read():
    homes, times, manifest = w.chart()
    return {
        "manifest": manifest,
        "active_ends": [homes[w.START], homes[w.END]],
        "gap_ceiling_per_slot": maxima(times),
        "CL": trial(times, 1 / 36),
        "CC": trial(times, -1 / 108),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
