"""Infer a symmetric electric price on the eleven-home tree, modulo a charge offset."""

import json
from functools import lru_cache
from itertools import combinations
from math import asin, hypot, sin, sqrt
from pathlib import Path

import numpy as np
from flint import fmpq_mat, fmpz_mat
from scipy.optimize import brentq

from ...dynamics import Sector
from . import rail_work as rail

OUT = Path(__file__).with_suffix(".json")
KEYS = list(combinations(range(11), 2))


@lru_cache(maxsize=1)
def chart():
    faces, data = rail.survey()
    paths, _, _ = rail.launch(faces, data)
    names = [faces["homes"][letter] for letter in rail.rm.NAMES]
    return paths, names, [tuple(row[:2]) for row in data["edges"]]


def menu():
    # Each row is 2d/3 on the columns R_ij. No prices or measurements enter.
    rows, settings = [], []
    for i, j in chart()[2]:
        for sites in combinations([k for k in range(11) if k not in (i, j)], 3):
            row = [0] * len(KEYS)
            for k in sites:
                row[KEYS.index(tuple(sorted((i, k))))] = -1
                row[KEYS.index(tuple(sorted((j, k))))] = 1
            rows.append(row)
            settings.append((i, j, sites))
    return rows, settings


@lru_cache(maxsize=1)
def design():
    rows, settings = menu()
    rref, _, rank = fmpz_mat(rows).transpose().rref()
    pivots = [next(j for j, x in enumerate(row) if x) for row in rref.tolist()[:rank]]
    assert rank == 54 and all(sum(row) == 0 for row in rows)
    square = fmpz_mat([rows[k][:-1] for k in pivots])
    inverse = fmpq_mat(square).inv()
    weights = fmpq_mat([row[:-1] for row in rows]) * inverse
    gain = max(sum(abs(x) for x in row) for row in weights.tolist())
    return (
        settings,
        pivots,
        int(square.det()),
        str(gain),
        np.array(inverse.tolist(), float),
    )


def read(q, edge, colours):
    paths, names, edges = chart()
    i, j = edge
    fields = q @ paths
    e = int(fields[edges.index(edge)])
    u, v = names[i], names[j]
    s = Sector([(u, v)], {u: colours[0], v: colours[1]}, [e])
    assert s.exterior == tuple({u: q[i] - e, v: q[j] + e}[h] for h in s.owners)
    assert s.fluxes[1][0] == e + q[j] - q[i]
    x = s.evolve(1)
    return np.array([abs(x[1]) ** 2, (1 - np.vdot(x, x[s.swaps[0]]).real) / 2])


def rates(setting):
    i, j, sites = setting
    q = np.zeros(11, dtype=int)
    q[i] = -3
    q[list(sites)] = 1
    return read(q, (i, j), (5, 0))


def calibration():
    # G,A carry two distinguishable +1 labels. Hold one further positive and a lower.
    q = np.array([1, 1, 1, -3] + [0] * 7)
    return read(q, (0, 1), (1, 2))[0]


def solve(reference, signs, inverse):
    g = asin(sqrt(reference))
    if not 0.78 <= g <= 0.79:
        raise ValueError("Outside exchange calibration")
    detunings = np.array(
        [
            brentq(
                lambda d, target=odd: predict(g, d)[1] - target, -0.05, 0.05, xtol=1e-15
            )
            for odd in signs
        ]
    )
    return g, np.append((2 / 3) * inverse @ detunings, 0.0)


def predict(g, d):
    w = hypot(g, d)
    p = (g * sin(w) / w) ** 2
    return np.array([p, 0.5 - d * p / g])


def report():
    settings, pivots, det, gain, inverse = design()
    ref = calibration()
    panel = np.array([rates(settings[t]) for t in pivots])
    g, R = solve(ref, panel[:, 1], inverse)
    held = [i for i in range(len(settings)) if i not in pivots]
    d = 1.5 * np.array(menu()[0]) @ R
    observed = np.array([rates(settings[k]) for k in held])
    forecasts = np.array([predict(g, d[k]) for k in held])
    guard = g * (0.5 - panel[:, 1]) / panel[:, 0]
    # Independent geometry check against enrolled path counts.
    paths = chart()[0]
    path = np.array([int(np.sum(abs(paths[i] - paths[j]))) for i, j in KEYS])
    chi = (R[np.argmax(path)] - R[np.argmin(path)]) / (max(path) - min(path))
    return {
        "manifest": rail.survey()[0]["runs"]["level202-r3000"],
        "labels": rail.rm.NAMES,
        "hop_reference": float(ref),
        "exchange": g,
        "calibration_indices": pivots,
        "hop_odd": panel.tolist(),
        "determinant": det,
        "gain": gain,
        "chi": float(chi),
        "max_pair_residual": float(max(abs(R - chi * (path - path[-1])))),
        "max_unused_hop_error": float(
            max(
                abs(predict(g, d[k])[0] - z[0])
                for k, z in zip(pivots, panel, strict=True)
            )
        ),
        "max_guard_error": float(max(abs(guard - d[pivots]))),
        "held": len(held),
        "max_held_error": float(np.max(abs(forecasts - observed))),
        "held_examples": [
            {
                "index": held[k],
                "forecast": forecasts[k].tolist(),
                "observed": observed[k].tolist(),
            }
            for k in (0, -1)
        ],
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
