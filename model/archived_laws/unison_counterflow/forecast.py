"""Forecast both next transfers from a measured overlap, earlier work and fresh opening voltages."""

from collections import Counter
import numpy as np
from .node import Band, obs, require, E
from .hour import leg
from .predict import depart, timely, agree

# Round outwards from just the first qualified Level 1 per-hand weighing.
METER = {"spindle": Band(0.374982, 0.375018), "loom": Band(0.499978, 0.500021)}


def reserve(m, paid, x, first, other):
    node = paid + x * (first - x / 2)
    if node.l <= 0:
        return None
    t = x * leg(m, paid, node)
    u = 1 - t
    if u.l <= 0:
        return None
    energy = node + m
    p = (node * (2 * m + node)).root()
    prediction = depart(energy, p, x, u, other)
    if prediction is None:
        return None
    z, _, end, angle, credit = prediction
    return z, credit, end, angle


def forecast(events, marks, unit, name, y, g, h, e, phase):
    # Use only the previous transition and two fresh opening gains
    # to select a trial and call reserve. Hold both new transfers back.
    m = METER[name]
    other = METER["loom" if name == "spindle" else "spindle"]
    results = Counter()
    example = None
    width = 0.0
    for s, hit in events:
        if s + 1 == len(y):
            continue
        if hit is None:
            results["change"] += 1
            continue
        _, _, common, _, _, _, who, now, k, dest, sense, way, target = hit
        results["forward"] += 1
        x = obs(y[s, who])
        first = sense * obs(g[s + 1, k])
        second = way * obs(g[s + 1, dest])
        pred = reserve(m, common, x, first, second)
        if pred is None:
            continue
        ctrl = reserve(other, common, x, first, second)
        # Now ask for the next records. These were absent from the estimate.
        z, credit, energy, phi = pred
        actual = y[s + 1, target]
        shift = phase[s + 1] * phase[s].conjugate()
        require(marks[s + 1, now] - marks[s, now] == unit[now], "local span")
        require(
            agree(z, actual) and agree(1 - z, y[s + 1, now]) and y[s + 1, who] == 0.0,
            "location",
        )
        require(
            agree(second - z, way * h[s + 1, dest])
            and agree(first - x, sense * h[s + 1, k]),
            "voltage",
        )
        require(agree(energy, e[s + 1], 4 * E), "power")
        require(timely(phi, shift), "phase")
        results["predicted"] += 1
        results["tight"] += int(z.width() < 0.01)
        results["positive"] += int(z.l > E)
        results["gave"] += int(credit.h < 0)
        results["took"] += int(credit.l > 0)
        width = max(width, z.width())
        if ctrl is None:
            results["control_open"] += 1
        else:
            results["reject"] += int(not agree(ctrl[0], actual))
            results["phase_reject"] += int(not timely(ctrl[3], shift))
        if example is None:
            example = dict(
                through=int(now),
                to=int(target),
                marks=[int(marks[u, now]) for u in (s, s + 1)],
                incoming=first.values(),
                voltage=second.values(),
                fraction=z.values(),
                actual=float(actual),
                phase=phi.values(),
                angle=float(-np.angle(shift)),
                energy=energy.values(),
                measured=float(e[s + 1]),
            )
    return dict(counts=dict(results), widest=width, example=example)
