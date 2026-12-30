"""Bound the guaranteed receipt count using only doors and opening budgets."""

from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "credits.py"))
chart = reader["chart"]


@cache
def adjacent(level, u):
    return tuple(v for v in chart["links"](level, u) if not chart["geom"]["drains"](level, v))


def guarantee(level, target, depth):
    """Minimize an issue lower bound over two missing units, including co-location."""
    layers = [set(adjacent(level, target))]
    for _ in range(depth):
        outer = {v for u in layers[-1] for v in adjacent(level, u)}
        layers.append(layers[-1] | outer)
    ids = {u: i for i, u in enumerate(sorted(layers[-1]))}
    sites = [ids[u] for u in layers[0]]
    sweeps = [[(ids[u], [ids[v] for v in adjacent(level, u)]) for u in group]
              for group in reversed(layers[:-1])]
    lower = []
    for i, j in combinations_with_replacement(range(len(ids)), 2):
        initial = [3] * len(ids)
        initial[i] -= 1
        initial[j] -= 1
        issued = initial
        for step in sweeps:
            new = [0] * len(ids)
            for k, peers in step:
                new[k] = initial[k] + sum(issued[v] // 3 for v in peers)
            issued = new
        lower.append(sum(issued[k] // 3 for k in sites))
    return min(lower), len(lower)


def transfer():
    # The five-sweep bound only reads the six-contact neighbourhood.
    # Check its extension at every residue, retaining both physical lanes.
    levels = range(12, 20)
    core = {u for pair in reader["listeners"](202) for u in pair}
    for _ in range(5):
        core |= {v for u in core for v in chart["links"](202, u)}
    edge = core | {v for u in core for v in chart["links"](202, u)}
    assert len(edge) == 463
    assert {v // (2 * 4**202) for v in edge} <= set(range(5))
    assert max(v % (2 * 4**202) for v in edge) < 2 * 4**12
    chart["structure"]()
    for level in levels:
        image = {u: chart["address"](level, u) for u in edge}
        sources = {h * 4**level // 4**202 for h in chart["geom"]["source_homes"]}
        assert sources.isdisjoint(v // 2 for v in image.values())
        for u in core:
            assert tuple(image[v] for v in chart["links"](202, u)) == chart["links"](level, image[u])


def verify():
    transfer()
    counts = 0
    limits = []
    for level in range(4, 20):
        used = set()
        for row, pair in enumerate(reader["listeners"](level)):
            for u in pair:
                assert u not in used
                used.add(u)
                assert not chart["geom"]["drains"](level, u)
                live = adjacent(level, u)
                assert len(live) == (2 if row == level % 8 else 3)
                assert all(len(adjacent(level, v)) >= 2 for v in live)
                floor, cases = guarantee(level, u, 5 if len(live) == 2 else 3)
                counts += cases
                limits.append(floor)
    assert min(limits) >= 5
    print(f"{counts} local deficit pairs with repetition, {len(limits)} listeners, minimum {min(limits)}.")
    return counts, limits


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
