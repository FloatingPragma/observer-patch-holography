"""Mount the two arms of each experiment without using a date."""

from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE / "motion.py"))


def mount(base):
    origin = base["origin"]
    graph = {int(u): row[0] for u, row in base["books"].items()}
    distance = M["M"]["distances"](graph, origin, 7)
    assert all(v in graph for u in distance for v in graph[u])

    def extend(path, target):
        if len(path) == target:
            yield path
        else:
            for v in sorted(graph[path[-1]]):
                if distance[v] == len(path)+1:
                    yield from extend(path+[v], target)

    def options(p):
        for inward in extend([p], 4):
            for witness in extend([p], 6):
                if inward[1] != witness[1]:
                    yield [inward, witness]

    for arms in product(*(options(p) for p in sorted(graph[origin]))):
        if len({v for arm in arms for path in arm for v in path}) == 27:
            return list(arms)
    raise ValueError("No separated mounting")


def extend_arms(base):
    """Keep the original routes and pick the first outward two-contact extension."""
    graph = {int(u): row[0] for u, row in base["books"].items()}
    d = M["M"]["distances"](graph, base["origin"], 8)
    arms = mount(base)
    used = set()
    for _, path in arms:
        v, w = min((v, w) for v in graph[path[-1]] if d.get(v) == 7
                   for w in graph[v] if d.get(w) == 8 and {v, w}.isdisjoint(used))
        path.extend([v, w])
        used.update((v, w))
    return arms


def settings():
    for key in ("3", "202"):
        for seed in (1477, 2411):
            yield key, seed
