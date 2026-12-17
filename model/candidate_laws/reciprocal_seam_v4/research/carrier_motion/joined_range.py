"""Use only the first-reception sign counts to select the joint survey.

The previous pulse forecasts enter the prediction of subsequent readings
only after the positions have been fixed. No angular chart enters the fit.
"""

import json
from itertools import combinations, product
from math import sqrt

import networkx as nx
import numpy as np

from .registration import HERE, digest

DATA = HERE / "joined_ranges.json"
PLAN = HERE / "joined_forecast.json"
PULSE = HERE / "loop_forecast.json"
NAMES = "ABCDEFGHI"
SIDES = ("ACEFG", "BDHI")
ANCHORS = ("BACF", "GDHI")
ALL = tuple(a + b for a, b in combinations(NAMES, 2))
Q = 1 / sqrt(5)
GRAM = (1 + Q) * np.eye(3) - Q * np.ones((3, 3))
ERR = 0.044
MOVING = 0.004
STOPS = list(range(17))


def readout(hit):
    k, ref, mix = hit
    assert 1 <= k <= 8
    n = 2 ** (28 + 2 * k)
    r, y = [2 * x / n - 1 for x in (ref, mix)]
    # Each signed mean has error at most .00061 times the ideal gain.
    assert abs(2**k * r - 1) < 0.00061
    assert 71.5 * 0.00061 / (2**k * r) < ERR
    return (73 + 143 * y / r) / 4


def norm(ab):
    a, b = ab
    return a + b * Q


def alphabet(m):
    # Every pair contributes +1, -1, +q or -q.
    count = m * (m - 1) // 2
    allowed = []
    for a in range(-count, count + 1):
        for b in range(-count, count + 1):
            pair = (m + 2 * a, 2 * b)
            if abs(a) + abs(b) <= count and not (count - a - b) % 2 and norm(pair) >= 0:
                allowed.append(pair)
    return sorted(allowed, key=norm)


def identify(value, m):
    allowed = alphabet(m)
    assert all(z > 0.16 for z in np.diff(list(map(norm, allowed))))
    near = [x for x in allowed if abs(norm(x) - value) < ERR]
    if len(near) != 1:
        raise ValueError("Unresolved transmitted length")
    return near[0]


def ranges(points):
    x = np.asarray(points, dtype=int)
    values = {}
    for e in ALL:
        a, b = [x[NAMES.index(i)] for i in e]
        step = a - b
        first = int(step @ step)
        values[e] = (first, first - int(step.sum()) ** 2)
    return values


def charts(graph):
    """Fix only the names of three directions at B. Enumerate all extensions."""
    edges = sorted("".join(sorted(e)) for e in graph.edges)
    fixed = {e: i for i, e in enumerate(e for e in edges if "B" in e)}
    assert len(fixed) == 3
    left = [e for e in edges if e not in fixed]
    for perm in product(range(3), repeat=len(left)):
        colour = {**fixed, **dict(zip(left, perm, strict=True))}
        if any(
            len({c for e, c in colour.items() if x in e}) != graph.degree(x)
            for x in graph
        ):
            continue
        points = {"B": np.zeros(3, dtype=int)}
        for i, j in nx.bfs_edges(graph, "B"):
            index = colour["".join(sorted(i + j))]
            sign = (-1) ** nx.shortest_path_length(graph, "B", i)
            points[j] = points[i] + sign * np.eye(3, dtype=int)[index]
        yield np.stack([points[x] for x in NAMES])


def fit(hits):
    graph = nx.Graph([tuple(edge) for edge, v in hits.items() if v[0] == 1])
    assert nx.is_tree(graph) and set(graph) == set(NAMES)
    m = {e: nx.shortest_path_length(graph, *e) for e in ALL}
    assert set(hits) == {e for e in ALL if m[e] <= 2} | {"FI"}
    lengths = {e: readout(h) for e, h in hits.items()}
    known = {e: identify(x, m[e]) for e, x in lengths.items()}
    choices = [
        p
        for p in charts(graph)
        if all(ranges(p)[e] == z for e, z in known.items() if m[e] <= 2)
    ]
    distinct = {tuple(ranges(p).values()) for p in choices}
    assert len(choices) == len(distinct) == 8
    options = [ranges(p)["FI"] for p in choices]
    selected = [p for p, s in zip(choices, options, strict=True) if s == known["FI"]]
    if len(selected) != 1:
        raise ValueError("Another joint position map remains")
    x = selected[0]
    return x, {
        "all_FI_options": options,
        "measured": lengths,
        "step_counts": m,
        "centred_at_B": x.tolist(),
        "squared": ranges(x),
    }


def squared(terms):
    d = np.zeros((9, 9))
    for (i, j), ab in terms.items():
        a, b = NAMES.index(i), NAMES.index(j)
        d[a, b] = d[b, a] = norm(ab)
    return d


def freeze():
    data = json.loads(DATA.read_bytes())
    results = {}
    for side in SIDES:
        _, result = fit(data["signed"][side])
        results[side] = result
    assert results[SIDES[0]]["squared"] == results[SIDES[1]]["squared"]
    past = json.loads(PULSE.read_bytes())
    assert data["manifest_sha256"] == past["manifest_sha256"]
    assert past["names"] == NAMES and past["stops"][: len(STOPS)] == STOPS
    for listener, side in zip("HK", SIDES, strict=True):
        # The A launch is the third preparation in the frozen pulse reader.
        previous = (
            np.array(past["predictions"][listener]["sites"][2])[STOPS] / past["scale"]
        )
        d = squared(results[side]["squared"])
        results[side]["mean_squared"] = np.round(previous @ d, 8).tolist()
    return {
        "manifest_sha256": data["manifest_sha256"],
        "ranges_sha256": digest(DATA),
        "previous_sha256": digest(PULSE),
        "order": NAMES,
        "anchors": dict(zip(SIDES, ANCHORS, strict=True)),
        "unused": [e for e in ALL if e not in data["signed"][SIDES[0]]],
        "stops": STOPS,
        "surveys": results,
    }


if __name__ == "__main__":
    print(json.dumps(freeze(), indent=1))
