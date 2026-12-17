"""Predict coherent, incoherent and sign-reversed comparison records from inferred fields."""

import cmath
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

from .solve import calendar, paths, solve

HERE = Path(__file__).resolve().parent


def matrices(reg, h, sender, j, flux):
    sites = reg["sites"]
    slots, m = calendar(reg, h)
    children, first, depth = paths(reg, h, sender)
    potential = {sender: 0.0}
    couplings = {}
    for x, items in children.items():
        for _, y, k, sign in items:
            potential[y] = potential[x] + j * (j + 2 * sign * flux[k]) / 108
            couplings[k] = (x, y)
    assert len(potential) == len(sites)
    g = pi / 4
    steps = []
    for t in range(1, m + 1):
        u = np.diag([cmath.exp(-1j * potential[x]) for x in sites])
        for k, r in slots.items():
            if r != t:
                continue
            x, y = couplings[k]
            a, b = potential[x], potential[y]
            d = (b - a) / 2
            z = sqrt(g * g + d * d)
            common = cmath.exp(-1j * ((a + b) / 2 + g))
            q = 1j * sin(z) / z
            i, w = sites.index(x), sites.index(y)
            u[i, i] = common * (cos(z) + q * d)
            u[w, w] = common * (cos(z) - q * d)
            u[i, w] = u[w, i] = common * q * g
        assert np.max(abs(u @ u.conj().T - np.eye(len(sites)))) < 1e-12
        steps.append(u)
    return steps, first, depth


def trial(reg, h, sender, j, flux):
    sites = reg["sites"]
    gates, first, depth = matrices(reg, h, sender, j, flux)
    p = len(gates)
    start = min(v for v in first.values() if v)
    s = sites.index(sender)
    times = [np.eye(len(sites))]
    erased = [times[0][:, s]]
    for t in range(start + 13 * p):
        step = gates[t % p]
        times.append(step @ times[-1])
        erased.append((abs(step) ** 2) @ erased[-1])
    echo = []
    for i, x in enumerate(sites):
        if x == sender:
            continue
        n = first[x]
        t = start + depth[x] * p
        y = times[t][s] @ times[n][i].conj() * times[n][i, s]
        q = abs(y) ** 2
        without = times[t][s, s]
        echo.append([x, t, 0.0, q, q + abs(without - y) ** 2, abs(without) ** 2])
    stops = [start + t * p for t in range(9, 14)]
    return {
        "echo": echo,
        "later": [(abs(times[k][:, s]) ** 2).tolist() for k in stops],
        "erased": [erased[k].tolist() for k in stops],
    }


def forecast(train):
    reg = train["registration"]
    result = {}
    for title, rows in train["cohorts"].items():
        report = solve(reg, rows)
        fields = report["recovered"]
        report["direct"] = [
            [trial(reg, h, s, j, fields) for s, j in reg["runs"]] for h in range(2)
        ]
        report["opposite"] = [
            [trial(reg, h, s, j, [-v for v in fields])["later"] for s, j in reg["runs"]]
            for h in range(2)
        ]
        result[title] = report
    return result


if __name__ == "__main__":
    train = json.loads((HERE / "train.json").read_text())
    pred = forecast(train)
    with (HERE / "forecast.json").open("x") as out:
        out.write(json.dumps(pred, separators=(",", ":")) + "\n")
    print({k: v["recovered"] for k, v in pred.items()})
