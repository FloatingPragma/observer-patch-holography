"""Measure every ordered simple path in observer 0's archived central panel."""

import json
from itertools import permutations, product

import networkx as nx

from . import compare as c
from . import pilot

HERE = c.HERE
BASE = 1597150000
V = pilot.RING
ANCHORS = dict(
    zip(
        V,
        ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1), (0, 1, 1), (0, 0, 1)),
        strict=True,
    )
)


def routes():
    c.registration()
    links = json.loads((c.RUN / "catalogue/central.json").read_bytes())
    graph = nx.Graph([tuple(r["owners"]) for r in links if r["depth"]])
    group = sorted(nx.node_connected_component(graph, pilot.C))
    for a, b in permutations(group, 2):
        yield from sorted(nx.all_simple_paths(graph, a, b))


def panels():
    for path in routes():
        r = pilot.study(path, 0, 5)
        hit = r["results"][-1]
        lag = hit["response_first"] - r["first"]
        assert lag > 0 and lag % r["period"] == 0
        yield [
            [s - BASE for s in path],
            r["first"],
            r["period"],
            hit["mark"],
            hit["joint_first"],
            hit["response_first"],
            hit["joint_probability"],
            hit["contrast_at_joint"],
            lag // r["period"],
        ]


def distance(a, b):
    return sum(abs(x - y) for x, y in zip(a, b, strict=True))


def infer(rows):
    """Use only endpoint names and the first detected response in sender visits."""
    d = {}
    for path, *_, value in rows:
        edge = BASE + path[0], BASE + path[-1]
        d[edge] = min(value, d.get(edge, value))
    return d


def fits(d):
    """Integer coordinate choices with the six pilot stations fixed."""
    assert all(
        distance(ANCHORS[a], ANCHORS[b]) == d[a, b] for a, b in permutations(V, 2)
    )
    choices = {}
    for home in sorted({x for x, _ in d} - set(V)):
        r = d[pilot.C, home]
        choices[home] = [
            x
            for x in product(range(-r, r + 1), repeat=3)
            if all(distance(x, ANCHORS[a]) == d[a, home] for a in V)
        ]
    order = sorted(choices, key=lambda x: len(choices[x]))

    def extend(assigned):
        i = len(assigned) - len(V)
        if i == len(order):
            yield assigned
            return
        name = order[i]
        for pt in choices[name]:
            if all(
                distance(pt, existing) == d[name, k] for k, existing in assigned.items()
            ):
                yield from extend({**assigned, name: pt})

    yield from extend(ANCHORS)


def report():
    rows = list(panels())
    d = infer(rows)
    xyz = list(fits(d))
    sites = sorted(xyz[0])
    assert all(d[a, b] == d[b, a] for a, b in d)
    return {
        "manifest": c.PIN,
        "short_address_base": BASE,
        "columns": [
            "path",
            "first_send",
            "period",
            "mark",
            "first_joint",
            "first_changed",
            "joint_probability",
            "change",
            "visits",
        ],
        "sites": [s - BASE for s in sites],
        "distance": [[d.get((a, b), 0) for a in sites] for b in sites],
        "integer_charts": [[list(pts[s]) for s in sites] for pts in xyz],
        "returns": rows,
    }


if __name__ == "__main__":
    print(json.dumps(report(), separators=(",", ":")))
