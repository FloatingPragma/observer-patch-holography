"""Bounds for irregular repeated contacts on the seven-write path."""

from fractions import Fraction as F
from itertools import accumulate
import json
from math import cos, sin, pi
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np

from ...dynamics import _layers
from . import neutral_reach

OUT = Path(__file__).with_suffix(".json")
START, END = 4, 449
PERIOD = 7
D = 325
RATES = (3, 5, 9, 11, 15, 21, 27)
TAIL = {92: F(5, 10**13), 145: F(2, 10**19), 444: F(1, 10**30)}


def chart():
    holders, slots = neutral_reach.chart()
    raw = json.loads(neutral_reach.f.OUT.read_bytes())
    order = sorted(range(START, END), key=raw["priorities"][1:].__getitem__)
    layers = _layers([(holders[i], holders[i + 1]) for i in order])
    assert len(layers) == PERIOD
    for j, layer in enumerate(layers, 1):
        assert all(slots[order[e]] == j for e in layer)
    return holders, slots - 1, raw["manifest"]


def warp(times, b):
    increments = np.sign(np.diff(times))
    assert np.all(increments)
    depths = np.r_[0, increments.cumsum()]
    offsets = times - PERIOD * depths / 2
    phases = np.r_[0, np.cumsum(b * np.arange(1, len(times)) * np.diff(offsets))]
    return depths, phases


def replay(times, x, b, n, effective=True):
    """Single occupied site. Reach the last contacts from x's first contact."""
    depths, phases = warp(times, b)
    beta = b * PERIOD / 2 if effective else b
    g = pi / 4
    w = np.hypot(g, b / 2)
    c = np.exp(-0.5j * b) * (cos(w) + 0.5j * b * sin(w) / w)
    s = 1j * g * sin(w) / w
    first = min((x - 1, x), key=times.__getitem__)
    v = np.zeros(len(times) + 1, complex)
    v[x] = np.exp(-1j * (b * (times[first] + 0.5) - beta / 2) * x)
    out = np.zeros_like(v)
    stop = n - 1
    entering = depths[first]
    # Use interior taps. Unreachable end positions have zero amplitude.
    end_times = times + PERIOD * ((stop - times) // PERIOD)
    js = np.arange(1, len(times))
    last = np.where(end_times[js - 1] > end_times[js], js - 1, js)
    leaving = depths[last] + 2 * (end_times[last] // PERIOD)
    for depth in range(entering, max(leaving) + 1):
        k = np.arange((first + depth - entering) % 2, len(times), 2)
        a = v[k] * np.exp(-0.5j * beta * k)
        z = v[k + 1] * np.exp(-0.5j * beta * (k + 1))
        v[k] = np.exp(-1j * (g + 0.5 * beta * k)) * (c * a + s * z)
        v[k + 1] = np.exp(-1j * (g + 0.5 * beta * (k + 1))) * (
            s * a + c.conjugate() * z
        )
        subset = leaving == depth
        y, e = js[subset], last[subset]
        out[y] = v[y] * np.exp(
            -1j
            * (
                (b * (stop - end_times[e] + 0.5) - beta / 2) * y
                + phases[e]
                - phases[first]
            )
        )
    return out


def profile(q):
    b = arb(q) / 108
    beta = b * PERIOD / 2
    g = arb.pi() / 4
    w = (g**2 + b**2 / 4).sqrt()
    s = g * w.sin() / w
    r = (1 - s**2).sqrt()
    e = acb(0, beta / 2).exp()
    a = {D + 1: acb(0), D: acb(1)}
    for j in range(D, 0, -1):
        a[j - 1] = -2 * e.conjugate() * (j * beta).sin() * a[j] / s - a[j + 1]
        a[-j] = (-1) ** j * a[j]
    a[-D - 1] = acb(0)
    norms = []
    for j in range(-D, D + 2):
        left = (acb(0, 1) * acb(0, j * beta).exp() * a[j] - s * e * a[j - 1]) / r
        norms.append(abs(a[j]) ** 2 + abs(left) ** 2)
    scale = sum(norms)
    assert 2 * s / (r * scale.sqrt()) < arb(1) / 10**49
    assert all(abs((j * beta).sin()) > arb(1) / 2000 for j in range(1, 2 * D + 2))
    return [(z / scale).sqrt() for z in norms]


def enclose():
    # A shifted pair of profiles controls each propagator entry. Two signs
    # and both directions contribute the factor four in the row/column sum.
    with ctx.workdps(430):
        result = {}
        for q in RATES:
            f = profile(q)
            partial = list(accumulate(f))
            values = {}
            for width, target in TAIL.items():
                tail = 4 * sum(
                    a * c for a, c in zip(partial, f[width + 1 :], strict=False)
                )
                scaled = tail * 10**31
                assert tail < arb(target.numerator) / target.denominator
                values[str(width)] = int(scaled.upper().ceil().unique_fmpz()) + 1
            result[str(q)] = values
        return result


def bound(marks, width, n):
    eps = F(1, 10**49)
    eta = (8 * D + 6) * 4000 * eps
    cost = (2 * n + 1) * (eta + 2 * n * (1 + eta) * eps)
    delta = (1 + 8 * n) * (TAIL[width] + cost) + 2 * n * n * (TAIL[444] + cost)
    prob = ((1 + 2 * n) * ((1 + delta) ** marks - 1)) ** 2
    return dict(
        charged=marks,
        writes=n,
        min_links=2 * width + 2,
        probability_times_10pow12=int(prob * 10**12) + 1,
    )


def read():
    holders, times, manifest = chart()
    x = 220
    b = -3 / 108
    n = 70
    a = replay(times, x, b, n)
    wrong = replay(times, x, b, n, False)
    return dict(
        manifest=manifest,
        interval=[holders[START], holders[END]],
        source=holders[x],
        writes=n,
        slope=b,
        return_probability=round(float(abs(a[x]) ** 2), 12),
        missing_wait_control=round(float(abs(wrong[x]) ** 2), 12),
        tail_upper_times_10pow31=enclose(),
        bounds=[bound(3, 92, 10000), bound(2, 145, 10**7)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
