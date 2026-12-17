"""A signed charge comparison at two echo separations on the same six homes."""

import json
from itertools import pairwise, permutations
from math import asin, hypot, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics as law
from ..echo import survey
from ..world import stress

OUT = Path(__file__).with_suffix(".json")
PATH = (796, 790, 1113, 1118, 1106, 1107)
ORDER = (2, 1, 3, 4, 0)
SLOTS = ((2,), (1, 3), (0, 4))
GUESTS = (1, 4, 0, 5)  # left and right at gap one, then gap two
PAIRS = tuple(permutations(range(6), 2))


def register():
    names, _, rows = stress.panel()  # verifies the catalogue and all receiver charts
    depths = {frozenset(k - stress.BASE for k in r["owners"]): r["depth"] for r in rows}
    rank = [depths[frozenset(e)] for e in pairwise(PATH)]
    assert sorted(range(5), key=rank.__getitem__) == list(ORDER)
    assert sum(e <= set(PATH) for e in depths) == 5
    receipt = json.loads((survey.HERE / "survey.json").read_bytes())
    assert receipt["manifest"] == stress.stream.PIN and receipt["sites"] == names
    lag = {}
    for path, first, period, _, joint, reply, _, contrast, count in receipt["returns"]:
        assert abs(contrast) > 2e-4 and joint == reply == first + period * count
        lag[tuple(path)] = count
    # Separate arrival tests on each segment, in both directions.
    for x, y in PAIRS:
        step = 1 if x < y else -1
        assert lag[tuple(PATH[k] for k in range(x, y + step, step))] == abs(x - y)
    all_paths = survey.infer(receipt["returns"])
    shortest = [
        [0 if i == j else all_paths[stress.BASE + i, stress.BASE + j] for j in PATH]
        for i in PATH
    ]
    assert all(shortest[x][y] == abs(x - y) for x in (2, 3) for y in GUESTS)
    return {
        "manifest": receipt["manifest"],
        "homes": list(PATH),
        "rank": rank,
        "panel": shortest,
    }


def fields(x, y, bias):
    return [bias + (y <= k) - 3 * (x <= k) for k in ORDER]


def opening(y, strict, bias):
    # Seat numbers follow the measured path. Links point left to right.
    stocks = [4] * 6
    stocks[y] = 1
    stocks[2:4] = (0, 6) if strict else (4, 5)
    edges = [(k, k + 1) for k in ORDER]
    state = law.primary(stocks, edges, fields(3, y, bias))
    assert len(state) == (4 if strict else 1)
    for w, f, _ in state:
        assert w.index(1) == y and list(f) == fields(w.index(5), y, bias)
    return state, edges


def reading(y, strict, bias=1):
    state, edges = opening(y, strict, bias)
    after = law.distribution(law.release(state, edges, 1))
    return float(sum(p for (w, _), p in after.items() if w[3] == 4))


def gaps(records):
    signed = [(a - 0.5) / p for p, a in records]
    return [signed[1] - signed[0], signed[3] - signed[2]]


def infer(p, a):
    """One right-side sharp and strict rate, with symmetric exterior and short phase."""
    t = (a - 0.5) / p
    z = hypot(1, t)
    g = asin(sqrt(p) * z) / z
    return g, 2 * g * t


def held(y, periods):
    """Charge −3 at C on a fresh strict copy. No earlier detectors."""
    state, edges = opening(y, True, 1)
    dist = law.distribution(law.release(state, edges, 3 * periods))
    return float(sum(p for (w, _), p in dist.items() if w[3] == 5))


def effective(g, slope, distance):
    """All-electric-link elimination leaves dynamics only on the two positions."""
    u = np.eye(len(PAIRS))
    for active in SLOTS:
        h = np.diag([slope * distance[x][y] for x, y in PAIRS]).astype(float)
        for k in active:
            sites = list(range(6))
            sites[k], sites[k + 1] = sites[k + 1], sites[k]
            for i, (x, y) in enumerate(PAIRS):
                h[i, i] += g
                h[i, PAIRS.index((sites[x], sites[y]))] -= g
        u = expm(-1j * h) @ u
    return u


def predict(u, y, periods):
    wave = np.linalg.matrix_power(u, periods)
    v = (wave[:, PAIRS.index((3, y))] - wave[:, PAIRS.index((2, y))]) / sqrt(2)
    return float(sum(abs(z) ** 2 for z, (x, _) in zip(v, PAIRS, strict=True) if x == 3))


def report():
    receipt = register()
    cases = []
    for bias in (1, 0):
        rates = [[reading(y, m, bias) for m in (False, True)] for y in GUESTS]
        cases.append({"left_in": bias, "rates": rates, "increments": gaps(rates)})
    receipt["settings"] = cases
    g, slope = infer(*cases[0]["rates"][1])
    path = [[abs(x - y) for y in range(6)] for x in range(6)]
    pol = effective(g, slope, path)
    other = effective(g, slope, receipt["panel"])
    flat = effective(g, slope, [[min(3, r) for r in row] for row in path])
    receipt["held"] = [
        [
            y,
            n,
            held(y, n),
            predict(pol, y, n),
            predict(other, y, n),
            predict(flat, y, n),
        ]
        for y in (0, 5)
        for n in (1, 4, 8, 12)
    ]
    return receipt


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
