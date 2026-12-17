"""Fit clock and path predictions in the two independently inferred echo maps."""

import json
from itertools import combinations

import numpy as np

from . import phase_order
from . import wave_map as wave
from .echo_map import EPS, PLAN, RAW
from .home_clock import LOCAL
from .registration import HERE, digest

TRIAL = HERE / "echo_trial.json"
PREDICTION = HERE / "echo_path.json"


def prewrite(rows):
    a, b, c, d, e, f = np.asarray(rows) * EPS
    live = (a - b) / 2
    scale = (c - d) / 2
    assert (
        np.max(abs(e - f)) < EPS
        and max(np.max(abs((x + y) / 2 - e)) for x, y in ((a, b), (c, d))) < 2 * EPS
    )
    n = int(np.argmax(abs(scale)))
    if abs(scale[n]) < 1e-3:
        raise ValueError("No forced response")
    coefficient = live[n] / scale[n]
    if abs(round(coefficient) - coefficient) > 1e-8 or abs(round(coefficient)) > 1:
        raise ValueError("Uncalibrated contact")
    return [round(coefficient), abs(scale[n])]


def decode(chart, raw):
    checks = {k: [prewrite(q) for q in group] for k, group in raw["checks"].items()}
    for z in checks["test"]:
        if z[0]:
            raise ValueError("Absence prediction fails")
    assert all(z[0] == 1 for z in checks["control"])
    d = chart["absence"]
    levels, gap = wave.line(raw["pilots"][-1])
    classes = [
        1
        + int(
            sum(np.diff(sorted(j - i for i in row.values() for j in row.values())) > 6)
        )
        for row in raw["pilots"]
    ]
    p, graph, order = wave.support(levels, raw["anonymous"])
    clocks = wave.clocks(levels, raw["calibration"])
    assert set(order) == set(clocks)
    distances = np.array(d["distances"])
    assert all(
        abs(distances[LOCAL.index(x), LOCAL.index(y)] - 1) < 1e-4
        for x, y in graph.edges
    )
    paths = wave.routes(order, clocks, d["sites"])
    residual = []
    for i, a in enumerate(LOCAL):
        for j, b in enumerate(LOCAL):
            if a + b in paths:
                z = paths[a + b]
                diff = abs(z["probability"] - p[j, i])
                assert diff < (len(z["active"]) + (72 if i == j else 9)) * wave.EPS
                residual.append(diff)
            else:
                assert p[j, i] == 0
    squares = {
        LOCAL[i] + LOCAL[j]: distances[i, j] ** 2 for i, j in combinations(range(9), 2)
    }
    frame = {
        "checks": checks,
        "classes": classes,
        "gap": gap,
        "levels": levels,
        "transfer": p.tolist(),
        "max_transfer_gap": max(residual),
        "order": sorted(list(pair) for pair in order.edges),
        "clocks": clocks,
        "sites": d["sites"],
        "squares": squares,
        "paths": paths,
    }
    return frame, phase_order.inverse(frame, raw["fringes"])


def make():
    plan = json.loads(PLAN.read_bytes())
    trial = json.loads(TRIAL.read_bytes())
    assert trial["plan"] == digest(PLAN) and plan["record"] == digest(RAW)
    assert plan["manifest_sha256"] == trial["manifest_sha256"]
    assert (
        trial["trials"] == wave.N
        and trial["bins"] == 10**12
        and trial["resolution"] == phase_order.DEN
    )
    labs = {}
    times = {}
    for t, p in plan["surveys"].items():
        labs[t], times[t] = decode(p, trial["surveys"][t])
    frames = {"receivers": labs, "agreement": wave.align(labs["A"], labs["B"])}
    return {
        "manifest_sha256": plan["manifest_sha256"],
        "trial": digest(TRIAL),
        "plan": digest(PLAN),
        **frames,
        "times": times,
        "agreement_by_trial": phase_order.compare(frames, times),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
