"""Reciprocal first arrivals and a five-seam discrimination on entry 1235."""

from itertools import combinations
import json
from math import cos, hypot, pi, sin
from pathlib import Path

import numpy as np

from ..row_26 import exterior_pair as ep
from ..row_26 import moving_ceiling as m

OUT = Path(__file__).with_suffix(".json")
# Forward names are indices in this string. The backwards chart reflects all eight.
SEATS = "123456LR"
LAYERS = ("L2 R5", "23 45", "12 34 56")
DIST = dict(zip(SEATS, [2, 1, 2, 3, 4, 5, 0, 5], strict=True))
TRIPLES = list(combinations(SEATS, 3))
INDEX = {frozenset(w): j for j, w in enumerate(TRIPLES)}
START = [INDEX[frozenset(SEATS[i] for i, a in enumerate(w) if a)] for w in m.n.WORDS]
REV = m.n.ID[[m.n.WORDS.index(w[::-1]) for w in m.n.WORDS]]
# Screening seams in order, with continuing count on that observer.
READ = (("56", 6), ("45", 6), ("34", 3), ("23", 3), ("L2", 3))


def pairs(t):
    return LAYERS[(t - 1) % 3].split()


def paths(stop):
    """Enumerate only charge histories. A first R hit ends its branch."""
    states = ["L"]
    for t in range(1, stop + 1):
        out = []
        for path in states:
            j = path[-1]
            out.append(path + j)
            for edge in pairs(t):
                if j in edge:
                    k = edge.replace(j, "")
                    if k != "R" or t == stop:
                        out.append(path + k)
        states = out
    return sorted(p for p in states if p[-1] == "R")


def column(path):
    """Carry all three upper positions, retaining neutral interference."""
    g = pi / 4
    d = 1 / 108
    w = hypot(g, d / 2)
    phase = np.exp(-1j * (g + d / 2))
    u = np.eye(len(TRIPLES), dtype=complex)[:, START]
    for t, (j, k) in enumerate(zip(path, path[1:]), 1):
        hold = DIST[j]
        for edge in pairs(t):
            a, b = edge
            perm = [
                INDEX[frozenset(b if x == a else a if x == b else x for x in word)]
                for word in TRIPLES
            ]
            if j not in edge:
                u = ((1 - 1j) * u + (1 + 1j) * u[perm]) / 2
                continue
            other = edge.replace(j, "")
            hold = min(DIST[j], DIST[other])
            if j == k:
                sign = DIST[other] - DIST[j]
                u *= phase * (cos(w) + 1j * sign * d * sin(w) / (2 * w))
            else:
                assert k == other
                u = phase * (1j * g * sin(w) / w) * u[perm]
        u *= np.exp(-1j * d * hold)
    return u


def bit(path, edge, t):
    """Nonzero field on an edge iff the marker is across it from L."""
    order = "L23456"
    return order.index(path[t]) >= order.index(edge[1])


def effect(routes, cols, mask=()):
    groups = {}
    for p, u in zip(routes, cols, strict=True):
        word = tuple(bit(p, *READ[i]) for i in mask)
        groups[word] = groups.get(word, 0) + u
    return sum(u.conj().T @ u for u in groups.values())


def sources():
    out = {
        "uniform": m.n.ID / 20,
        "moving": m.table(1, 1, -1) / 20,
        "reverse": m.table(1, -1, 1) / 20,
    }
    for key, d in ep.differences().items():
        out[key + "_low"] = ep.arm(d, ep.LOW)
        out[key + "_high"] = ep.arm(d, ep.HIGH)
    return out


def both(e, x):
    return [float(np.vdot(e, a).real) for a in (x, REV @ x @ REV)]


def report():
    inputs = sources()
    records = {}
    for stop in (7, 10, 13):
        routes = paths(stop)
        cols = list(map(column, routes))
        e = effect(routes, cols)
        records[str(stop)] = {key: both(e, x) for key, x in inputs.items()}
        if stop == 10:
            masks = {}
            for size in range(6):
                for mask in combinations(range(5), size):
                    name = " ".join(READ[i][0] for i in mask) or "none"
                    masks[name] = both(effect(routes, cols, mask), inputs["moving"])
            six = routes
    return dict(
        manifest=m.report()["manifest"],
        entry="1235",
        senders=[1370901771, 1370901769],
        first_hit=records,
        routes_10=six,
        marked_10=masks,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
