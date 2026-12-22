"""Sharp bounds for the observed station legs in a static reciprocal metric."""

from hashlib import sha256
from itertools import combinations
import json

from .returns import HERE, STATIONS


def shortest(n, arcs):
    """All shortest directed sums, witnessed by lists of observed leg indices."""
    paths = {(i, i): (0, []) for i in range(n)}
    for i, j, t, k in arcs:
        assert i != j and t > 0
        if (i, j) not in paths or paths[i, j][0] > t:
            paths[i, j] = (t, [k])
    for a in range(n):
        for i in range(n):
            if (i, a) not in paths:
                continue
            for j in range(n):
                if (a, j) not in paths:
                    continue
                v, x = paths[i, a]
                w, y = paths[a, j]
                if (i, j) not in paths or v + w < paths[i, j][0]:
                    paths[i, j] = (v + w, x + y)
    return paths


def witness(n, arcs, paths, a, b):
    # For an unbounded pair the same construction works for every larger cap.
    cap = 1 + max(t for t, _ in paths.values())
    g, h = ([paths.get((i, k), (cap, []))[0] for k in range(n)] for i in (a, b))
    x = [u - v for u, v in zip(g, h, strict=True)]
    offset = [-u - v for u, v in zip(g, h, strict=True)]
    for i, j, t, _ in arcs:
        assert g[j] - g[i] <= t and h[j] - h[i] <= t
        assert abs(x[j] - x[i]) <= 2 * t + offset[j] - offset[i]
    assert x[b] - x[a] == g[b] + h[a]
    forward = paths.get((a, b))
    reverse = paths.get((b, a))
    upper = g[b] + h[a] if forward and reverse else None
    return dict(
        forward=forward,
        reverse=reverse,
        twice_upper=upper,
        cap=cap,
        twice_position=x,
        twice_offset=offset,
    )


def saturation(n, arcs):
    unique = {}
    for i, j, t, k in arcs:
        if (i, j) in unique:
            prior, index = unique[i, j]
            if t != prior:
                return dict(different_lags=[index, k])
        unique[i, j] = (t, k)
    # The remaining panels have a single link per connected component.
    # Choose twice the offset difference to equalize opposite travel times.
    offset = [0] * n
    for i, j in unique:
        if i < j and (j, i) in unique:
            offset[j] = unique[j, i][0] - unique[i, j][0]
    positions = [None] * n
    for i in range(n):
        if positions[i] is not None:
            continue
        positions[i] = 1 + max((x for x in positions if x is not None), default=0)
        for a, b in unique:
            if i == a or i == b:
                j = b if i == a else a
                positions[j] = (
                    positions[i] + 2 * unique[a, b][0] + offset[b] - offset[a]
                )
    assert len(set(positions)) == n
    assert all(
        abs(positions[j] - positions[i]) == 2 * t + offset[j] - offset[i]
        for i, j, t, _ in arcs
    )
    return dict(twice_position=positions, twice_offset=offset)


def bounds(legs):
    n = len(STATIONS)
    arcs = [
        (STATIONS.index(i), STATIONS.index(j), t - s, k)
        for k, (i, s, j, t, _) in enumerate(legs)
    ]
    paths = shortest(n, arcs)
    undirected = shortest(n, arcs + [(j, i, t, k) for i, j, t, k in arcs])
    table = []
    for a, b in combinations(range(n), 2):
        record = witness(n, arcs, paths, a, b)
        entry = undirected.get((a, b))
        # The undirected distance potential realizes the aligned-clock bound.
        cap = 1 + max(t for t, _ in undirected.values())
        x = [undirected.get((a, i), (cap, []))[0] for i in range(n)]
        assert all(abs(x[j] - x[i]) <= t for i, j, t, _ in arcs)
        if entry:
            assert abs(x[b] - x[a]) == entry[0]
        table.append(dict(pair=[STATIONS[a], STATIONS[b]], aligned=entry, **record))
    # Tiny distinct positions in one or three dimensions, with zero clock offsets.
    # Units of 1/16. The three-dimensional choice has full affine span.
    examples = [
        [[i] for i in range(n)],
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]],
    ]
    for coords in examples:
        assert all(
            sum((a - b) ** 2 for a, b in zip(coords[i], coords[j], strict=True))
            < (16 * t) ** 2
            for i, j, t, _ in arcs
        )
    return dict(pairs=table, saturation=saturation(n, arcs), small=examples)


def run():
    raw = (HERE / "returns.json").read_bytes()
    return dict(
        plan=sha256((HERE / "CLOCKS_PLAN.md").read_bytes()).hexdigest(),
        returns=sha256(raw).hexdigest(),
        histories={
            seed: bounds(h["legs"]) for seed, h in json.loads(raw)["histories"].items()
        },
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
