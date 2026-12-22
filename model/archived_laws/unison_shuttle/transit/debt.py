"""Integer obstructions to aligned reciprocal distances on the first 500 labels.

Use the saved bounds with no arguments. For a full check supply four L3
archive roots in timing.py order.
"""

from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

import numpy as np

from . import surveys, timing

HERE = Path(__file__).parent
PAIRS = tuple(combinations(range(5), 2))
HOMES = (0, 654, 572, 1204, 1019)
# Each row gives a tested waiting allowance, zero-sum weights and a
# strictly positive lower bound for the weighted squared-distance sum.
WITNESSES = {
    "717002": (4, (1, 1, 0, -1, -1), 5),
    "818010": (5, (1, 1, 0, -1, -1), 10),
    "919006": (5, (5, 5, 0, -4, -6), 14),
    "1020040": (4, (1, 1, -1, 0, -1), 23),
}


def endpoints(table):
    """Reciprocal slow and fast lags. Censoring contributes 501-n only to slow."""
    if table.shape != (500, 5, 5) or table.dtype != np.dtype("<i2"):
        raise ValueError("expected five stations and 500 little-endian clock labels")
    n = np.arange(1, 501, dtype=int)
    out = []
    for i, j in PAIRS:
        values = table[:, [i, j], [j, i]]
        lag = values - n[:, None]
        known = lag[values <= 500]
        if not len(known) or lag.min() < 0 or values.max() > 501:
            raise ValueError("incomplete or invalid pair")
        out.append((int(lag.max()), int(known.min())))
    return out


def saved(fit):
    slow, fast = fit["large"], fit["small"]
    return [
        (max(slow[i][j], slow[j][i]), min(fast[i][j], fast[j][i])) for i, j in PAIRS
    ]


def check(bounds, s, c):
    """Lower bound on −||sum_i c_i x_i||² in any Euclidean dimension."""
    if len(c) != 5 or sum(c) or not all(type(x) is int for x in c):
        raise ValueError("expected five zero-sum integers")
    total = 0
    for (i, j), (slow, fast) in zip(PAIRS, bounds, strict=True):
        coefficient = c[i] * c[j]
        radius = max(0, slow - 1 - s) if coefficient > 0 else fast
        total += coefficient * radius**2
    return total


def find(bounds):
    """Small integer search only. A search miss does not certify feasibility."""
    candidates = []
    for initial in product(range(-6, 7), repeat=4):
        if not any(initial) or abs(sum(initial)) > 6:
            continue
        if next(x for x in initial if x) > 0:
            candidates.append(initial + (-sum(initial),))
    candidates.sort(key=lambda x: (sum(map(abs, x)), max(map(abs, x))))
    c = np.asarray(candidates, dtype=np.int64)
    i, j = np.array(PAIRS).T
    factors = c[:, i] * c[:, j]
    slow, fast = np.asarray(bounds, dtype=np.int64).T
    negative = np.minimum(factors, 0) @ fast**2
    for s in reversed(range(int(slow.max()))):
        lower = negative + np.maximum(factors, 0) @ np.maximum(slow - 1 - s, 0) ** 2
        winners = np.flatnonzero(lower > 0)
        if len(winners):
            ix = int(winners[0])
            return s, candidates[ix], int(lower[ix])
    return None


def placement(bounds, s):
    """Solve on a line including coincidences, with positions in sixths.

    Constraints x_j−x_i ≤ b give an arc i to j of cost b. Tighten strict
    integer upper bounds by 1/6. In a feasible original system each simple
    cycle has nonnegative cost, at least one if it contains a strict edge.
    At most five edges occur, so tightening never creates a negative cycle.
    Conversely a tightened placement satisfies the original inequalities.
    """
    for rank in permutations(range(5)):
        if rank[0] > rank[1]:
            continue  # global reflection
        arcs = []
        for (i, j), (slow, fast) in zip(PAIRS, bounds, strict=True):
            if rank[i] > rank[j]:
                i, j = j, i
            arcs.append((i, j, 6 * fast))
            arcs.append((j, i, -max(0, 6 * (slow - 1 - s) + 1)))
        # Bellman–Ford with a zero source arc to every station.
        x = [0] * 5
        for _ in range(5):
            old = x.copy()
            for i, j, cost in arcs:
                x[j] = min(x[j], old[i] + cost)
            if old == x:
                for (i, j), (slow, fast) in zip(PAIRS, bounds, strict=True):
                    assert 6 * (slow - 1 - s) < abs(x[i] - x[j]) <= 6 * fast
                return tuple(y - x[0] for y in x)
    return None


def line_minimum(bounds):
    for s in range(max(slow for slow, _ in bounds) + 1):
        point = placement(bounds, s)
        if point is not None:
            return s, point
    raise ValueError("no placement")


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum(
        (-1) ** j * entry * determinant([r[:j] + r[j + 1 :] for r in rows[1:]])
        for j, entry in enumerate(rows[0])
    )


def attained(bounds, scale, models, line, minimum):
    """Check dimensions and upper witnesses with exact integers only."""
    for d, model in zip((1, 2, 3), models, strict=True):
        assert d == model["dimension"]
        wait = model["wait"]
        assert wait == (line if d == 1 else minimum)
        points = model["coordinates"]
        assert points[0] == [0] * d and len(points) == 5
        assert all(len(x) == d and all(type(n) is int for n in x) for x in points)
        assert any(determinant(minor) for minor in combinations(points[1:], d))
        for (i, j), (slow, fast) in zip(PAIRS, bounds, strict=True):
            a, b = points[i], points[j]
            r2 = sum((x - y) ** 2 for x, y in zip(a, b, strict=True))
            assert (scale * max(0, slow - 1 - wait)) ** 2 < r2 <= (scale * fast) ** 2


def load(path, report):
    info, tape, digest = surveys.open_survey(path, 0)
    assert digest == report["manifest"]
    table = timing.arrivals(info, tape, end=500)
    if sha256(table.tobytes()).hexdigest() != report["table"]:
        raise ValueError("changed timing table")
    return endpoints(table)


def run(*roots):
    report = json.loads((HERE / "timing.json").read_bytes())
    stored = json.loads((HERE / "waiting.json").read_bytes())
    assert report["stations"] == stored["homes"] == list(HOMES)
    if roots and len(roots) != len(WITNESSES):
        raise ValueError("supply all four runs in order")
    for n, (key, proof) in enumerate(WITNESSES.items()):
        row = stored["histories"][key]
        assert row["manifest"] == report["histories"][key]["manifest"]
        bounds = saved(row["fit"])
        if roots:
            assert bounds == load(roots[n], report["histories"][key])
        s, weights, expected = proof
        assert check(bounds, s, weights) == expected > 0
        assert find(bounds) == proof
        line, coordinates = line_minimum(bounds)
        attained(bounds, stored["scale"], row["fit"]["models"], line, s + 1)
        print(key, "at", s, weights, "gives", expected, "so s >=", s + 1)
        print("line minimum", line, "positions in sixths", coordinates)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
