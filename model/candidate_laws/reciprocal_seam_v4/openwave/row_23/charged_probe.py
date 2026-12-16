"""Reconstruct the delayed two-pair response from one terminal bin."""

import json
from math import atan, hypot, tan
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ...dynamics import Sector
from . import star_memory as sm

OUT = Path(__file__).with_suffix(".json")


def panel(charged):
    """AD occupies the outer two seats. Neutral copy uses uppers in vacuum."""
    s, order, codes = sm.apparatus()
    assert codes == [0, -4, 156, 152, -8, 160]
    if not charged:
        s = Sector(
            s.edges,
            {i: 4 if t == 5 else 0 for i, t in zip(s.owners, s.initial, strict=True)},
            [0] * 3,
        )
        assert not any(s.exterior)
    assert order[0] == 0 and s.swaps[2, 0] == order[1]
    assert s.swaps[1, order[1]] == order[3]
    edge = s.edges[2]
    pair = Sector(
        [edge], {k: s.initial[s.owners.index(k)] for k in edge}, [s.fluxes[0][2]]
    )
    return s, order, pair


def record(charged):
    s, order, pair = panel(charged)

    def read(device, count, other):
        def rate(phase):
            x = device.launch()
            x[other] = phase
            x /= np.linalg.norm(x)
            return float(abs(device.evolve(count, x)[0]) ** 2)

        return [rate(k) for k in [0, 1, -1, 1j, -1j]]

    return {
        "outer": read(pair, 1, 1),
        "ac": read(s, 2, order[1]),
        "bc": read(s, 2, order[3]),
        "later": read(s, 4, order[1]),
    }


def ratio(values, i=1j):
    p, plus, minus, right, left = values
    return ((plus - minus) - i * (right - left)) / (2 * p)


def decode(raw, i=1j):
    u, A, B, C = (ratio(raw[k], i) for k in ("outer", "ac", "bc", "later"))
    v = -u / u.conjugate()
    w = 1 / (1 + abs(u) ** 2)
    a = A / u
    t = B / u**2
    D = 1 + 2 * u * A + u * u * B
    F = u + (v + u * u) * A + u * v * B
    r = w * (C * D - a * F) / u
    pole = -a.conjugate() * r / (1 - abs(a) ** 2)
    return u, v, w, a, t, r, pole


def connected(data, z):
    _, _, _, a, t, r, pole = data
    return (a + z * r / (1 - z * pole)) ** 2 / t


def price(g, d):
    """Prompt phase after the exchange phase cancels. d=8 chi."""
    w = hypot(g, d)
    return 2 * (atan(d * tan(w) / w) - d)


def calibrate(neutral, charged):
    """Only the first period, with no hidden or outer phase supplied."""

    def prompt(raw):
        return ratio(raw["ac"]) ** 2 / ratio(raw["bc"])

    zero = prompt(neutral)
    g = -np.angle(zero) / 2
    shift = np.angle(prompt(charged) / zero)
    d = brentq(lambda d: price(g, d) - shift, -0.1, 0.1, xtol=1e-15)
    return float(g), d / 8


def forecast(data, periods, phase=0):
    """Unresolved intermediates. One accumulator per type of crossing."""
    u, v, w, a, t, r, pole = data
    x = [1, phase, 0, 0]
    y = [0, 0]
    for _ in range(periods):
        first, h, k, j = x
        h1, k1 = a * h + y[0], a * k + y[1]
        y = [r * h + pole * y[0], r * k + pole * y[1]]
        x = [
            w * f
            for f in (
                first + u * (h1 + k1) + u * u * t * j,
                u * first + v * h1 + u * u * k1 + u * v * t * j,
                u * first + u * u * h1 + v * k1 + u * v * t * j,
                u * u * first + u * v * (h1 + k1) + v * v * t * j,
            )
        ]
    return abs(x[0]) ** 2 / (1 + abs(phase) ** 2)


def trial(charged):
    raw = record(charged)
    data = decode(raw)
    s, order, _ = panel(charged)
    x = s.launch()
    x[order[1]] = 1j
    x /= np.sqrt(2)

    def parts(z):
        return [float(z.real), float(z.imag)]

    a = data[3]
    return {
        "rates": raw,
        "prompt": parts(a * a / data[4]),
        "pole": parts(data[-1]),
        "connected": [parts(connected(data, k)) for k in (1, 1j, -1, -1j)],
        "peak_slope": 2 * (1 + abs(a)) / (1 - abs(a)),
        "held_at_six": forecast(data, 3, 1j),
        "direct_at_six": float(abs(s.evolve(6, x)[0]) ** 2),
        "flipped_at_four": forecast((*data[:5], -data[5], -data[6]), 2, 1),
    }


def report():
    s, _, _ = panel(True)
    faces, *_ = sm.stars.rail_work.survey()
    charged, neutral = trial(True), trial(False)
    g, chi = calibrate(neutral["rates"], charged["rates"])
    # Before using the later rates, predict the intermediate multiplier
    # relative to the direct AD amplitude in one period.
    outer, w, _, gamma = sm.blocks(g, chi)
    pole = gamma * w[1, 1] * abs(outer[0, 0]) / outer[0, 0]
    return {
        "manifest": faces["runs"]["level202-r3000"],
        "edges": s.edges,
        "exchange": g,
        "price": chi,
        "predicted_pole": [pole.real, pole.imag],
        "charged": charged,
        "neutral": neutral,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
