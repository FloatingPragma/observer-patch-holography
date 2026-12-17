"""First arrivals of a monitored charge, with signed background controls."""

import json
from itertools import pairwise
from math import asin, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from ... import dynamics as law
from ...research.holography.common.settled.walk import survey

FILE = Path(__file__).with_suffix(".json")


def visits(ranks, fields, tag=5, background=1):
    """Full release matrices on a prepared isolated path, including idle intervals."""
    assert tag != background and len(fields) == len(ranks)
    names = range(len(fields) + 1)
    edges = sorted(pairwise(names), key=lambda edge: ranks[edge[0]])
    sector = law.Sector(
        edges,
        {i: background if i else tag for i in names},
        [fields[i] for i, _ in edges],
    )
    where = [
        sector.words.index(tuple(tag if k == j else background for k in names))
        for j in names
    ]
    q = law.Q[tag] - law.Q[background]
    for j, pos in enumerate(where):
        assert tuple(sector.fluxes[pos]) == tuple(
            fields[i] - q * (i < j) for i, _ in edges
        )
    layers = []
    for active in sector.layers:
        u = expm(-1j * sector._generator(active))
        prob = abs(u[np.ix_(where, where)]) ** 2
        layers.append(([edges[k][0] for k in active], prob))
    return layers


def observed(layers):
    """Stop on incoming contact 0 or r. Solve at actual layer and seat, before acting."""
    size = len(layers[0][1])
    count = len(layers)
    origin = next(k for k, (edges, _) in enumerate(layers) if 0 in edges)
    departure = layers[origin][1][1, 0]
    rates = []
    for r in range(1, size - 1):
        mat = np.eye(count * size)
        rhs = np.zeros(count * size)
        for k, (edges, prob) in enumerate(layers):
            for j in range(size):
                row = k * size + j
                if 0 in edges and j <= 1:
                    continue
                if r in edges and r <= j <= r + 1:
                    rhs[row] = 1
                    continue
                start = (k + 1) % count * size
                mat[row, start : start + size] -= prob[:, j]
        chance = np.linalg.solve(mat, rhs)[(origin + 1) % count * size + 1]
        rates.append(float(departure * chance))
    return rates


def transfer(g, d2):
    w = sqrt(g * g + d2)
    return (g * sin(w) / w) ** 2


def predict(g, chi, q, fields):
    # The final contact reports its input, before its own transfer.
    rates = []
    resistance = 1
    for j, e in enumerate(fields[:-1]):
        d = (q * q - 2 * q * e) * chi / 2
        p = transfer(g, d * d)
        if j == 0:
            departure = p
        else:
            resistance += (1 - p) / p
        rates.append(departure / resistance)
    return rates


def recover(g, rates):
    p = rates[0]
    hops = [p] + [1 / (1 + p * (1 / y - 1 / x)) for x, y in pairwise(rates)]
    return [
        brentq(
            lambda d2, h=h: transfer(g, d2) - min(h, sin(g) ** 2),
            0,
            (pi / 2) ** 2 - g * g,
            xtol=1e-15,
        )
        for h in hops
    ]


def decode(neutral, panels, q):
    g = asin(sqrt(neutral[0]))
    columns = [recover(g, row) for row in panels]
    inferred = []
    for lo, mid, hi in zip(*columns, strict=True):
        chi2 = (lo - 2 * mid + hi) / (2 * q * q)
        field = q / 2 + (hi - lo) / (4 * q * q * chi2)
        inferred.append((sqrt(chi2), field))
    return g, inferred


def experiment(ranks):
    m = len(ranks)

    def arm(fields, tag=5, background=1):
        return observed(visits(ranks, fields, tag, background))

    neutral = arm([0] * m, 4, 0)
    fields = [-2, 5] + [-2] * (m - 2)
    rates = [arm([e + b for e in fields]) for b in (-1, 0, 1)]
    g, decoded = decode(neutral, rates, -4)
    # Transfer the source price alone to the rest. No observation of the last field.
    held = predict(g, decoded[0][0], -4, [round(e) + 2 for _, e in decoded] + [0])
    return {
        "neutral": neutral,
        "fields": fields,
        "negative_zero_positive": rates,
        "inferred": decoded,
        "held_plus_two": arm([e + 2 for e in fields]),
        "forecast": held,
        "r_times_hit": {
            name: [(j + 1) * f for j, f in enumerate(y)]
            for name, y in {
                "uniform_zero": arm([0] * m),
                "uniform_plus_three": arm([3] * m),
                "uniform_minus_three": arm([-3] * m),
                "increasing": arm([i - 2 for i in range(m)]),
                "defect": rates[1],
            }.items()
        },
    }


def report():
    return {
        "manifest": survey.stream.PIN,
        "paths": {
            k: {"homes": homes, "ranks": ranks, **experiment(ranks)}
            for k, (homes, ranks) in survey.sources().items()
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
