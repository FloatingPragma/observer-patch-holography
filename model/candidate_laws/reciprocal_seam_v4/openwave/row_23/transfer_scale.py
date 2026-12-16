"""Two measured reference gaps, read by the same terminal position question."""

import json
from math import acos, atan2, cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ...dynamics import Sector
from . import star_memory as sm

OUT = Path(__file__).with_suffix(".json")
Z = np.array([0.0, 0.0, 1.0])


def panel(charged):
    edges = sm.apparatus()[0].edges
    (b, c), (a, _), (_, d) = edges
    homes = [a, b, c, d]
    labels = [5, 1, 1, 1] if charged else [4, 0, 0, 0]
    s = Sector(
        edges,
        dict(zip(homes, labels, strict=True)),
        [-2, -3, -1] if charged else [0] * 3,
    )
    assert not any(s.exterior) and s.layers == ((0,), (1, 2))
    order = [
        next(i for i, w in enumerate(s.words) if w[s.owners.index(h)] == labels[0])
        for h in homes
    ]
    return s, order


def frame(order, parity):
    left, middle, other, right = np.eye(4)[order]
    return np.column_stack([left + parity * right, middle + parity * other]) / sqrt(2)


def readings(s, order, parity, periods=3, flip=False):
    """Launch +x,+y,+z. Ask A and D if the mark is at either seat."""
    outer, inner = frame(order, parity).T
    inputs = [(outer + inner) / sqrt(2), (outer + 1j * inner) / sqrt(2), outer]
    if flip:
        inputs = [v[s.swaps[0]] for v in inputs]
    return [
        [float(sum(abs(s.evolve(2 * n, v)[order[::3]]) ** 2)) for v in inputs]
        for n in range(1, periods + 1)
    ]


def sharp_bins(rates, root=sqrt):
    """Ask only about A or D on a sharp A launch. No common hop rate assumed."""
    misses = [0] + [1 - p for p in rates[:4]]
    a = misses[1]
    b, u, v = [(misses[j + 1] + misses[j - 1]) / 2 - misses[j] for j in (1, 2, 3)]
    c, d = (a + u) / 2, (3 * b + v) / 4
    det = a * c - b * b
    total = (a * d - b * c) / det
    product = (b * d - c * c) / det
    diff = root(total * total - 4 * product)
    lo, hi = (total + diff) / 2, (total - diff) / 2
    return [(x, 2 * (b - a * y) / (x - y)) for x, y in [(lo, hi), (hi, lo)]]


def sharp_records(panels):
    raw = [
        [float(sum(abs(s.evolve(2 * j)[order[::3]]) ** 2)) for j in range(1, 6)]
        for s, order in panels
    ]
    bins = []
    for (u, a), (v, b) in zip(*(sharp_bins(row) for row in raw), strict=True):
        g = acos(sqrt(1 - a))

        def residual(chi, g=g, b=b):
            w = hypot(g, 4 * chi)
            return (g * sin(w) / w) ** 2 - b

        price = brentq(residual, 0, 0.025, xtol=1e-15)
        bins.append(
            {
                "neutral_gap": acos(u),
                "live_gap": acos(v),
                "neutral_hop": a,
                "live_hop": b,
                "abs_price": price,
            }
        )
    held = [
        1
        - sum(
            elt[k + "_hop"]
            * (sin(5 * elt[k + "_gap"] / 2) / sin(elt[k + "_gap"] / 2)) ** 2
            / 2
            for elt in bins
        )
        for k in ("neutral", "live")
    ]
    return {
        "neutral_rates": raw[0],
        "live_rates": raw[1],
        "bins": bins,
        "held_ten": held,
    }


def transverse(rows, i=1j):
    """R z from two rows R^T z and (R^T)^2 z, in complex xy coordinates."""
    (x, y, z), (u, v, w) = rows
    return (w - z * z + i * (x * v - y * u)) / (x - i * y)


def decode(rates):
    rows = 2 * np.array(rates[:2]) - 1
    a, b = rows
    first, second = Z - a, a - b
    axis = np.cross(first, second)
    axis /= np.linalg.norm(axis)
    xy = transverse(rows)
    y = sqrt((1 - a[2]) / 2)
    c, z = xy.imag / (2 * y), -xy.real / (2 * y)
    w = acos(c)
    phase = complex(a[0], a[1]) / xy.conjugate()
    return {
        "gap": acos(first @ second / (first @ first)),
        "axis": axis.tolist(),
        "g": y * w / sin(w),
        "chi": z * w / (4 * sin(w)),
        "middle": atan2(phase.imag, phase.real) / 2,
    }


def transfer(axis, record):
    return sin(record["gap"] / 2) ** 2 * (1 - (np.array(axis) @ record["axis"]) ** 2)


def predict(g, chi, parity, axis, shift=0.0):
    """Forecast from the independently specified electric and exchange terms."""
    d = 4 * chi
    w = hypot(g, d)
    c, y, z = cos(w), g * sin(w) / w, d * sin(w) / w
    theta = g * (1 - parity) / 2 - d + shift
    u, v = cos(theta), sin(theta)
    vec = np.array([y * u, y * v, c * v - z * u])
    half = acos(c * u + z * v)
    return {
        "gap": 2 * half,
        "transfer": float(np.linalg.norm(np.cross(axis, vec)) ** 2),
        "outer_six": 1 - y * y * (sin(3 * half) / sin(half)) ** 2,
    }


def report():
    neutral, live = panel(False), panel(True)
    data = {}
    for label, parity in (("even", 1), ("odd", -1)):
        a = readings(*neutral, parity, periods=2)
        b = readings(*live, parity)
        ref, actual = decode(a), decode(b)
        if parity == 1:
            gain, price = ref["gap"] / 2, actual["chi"]
        pred = predict(gain, price, parity, ref["axis"])
        flip = predict(
            gain, price, parity, ref["axis"], pi / 2 if parity == -1 else 0.0
        )
        data[label] = {
            "neutral_rates": a,
            "live_rates": b,
            "neutral": ref,
            "live": actual,
            "transfer": transfer(ref["axis"], actual),
            "forecast": pred,
            "booked_launch_rates": readings(*live, parity, periods=1, flip=True)[0],
            "booked_transfer": flip["transfer"],
            "raised_price": predict(gain, 1.25 * price, parity, ref["axis"]),
        }
    faces = sm.stars.rail_work.survey()[0]
    return dict(
        manifest=faces["runs"]["level202-r3000"],
        edges=live[0].edges,
        sharp=sharp_records((neutral, live)),
        **data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
