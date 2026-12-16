"""Send the pulse itself. Compare an ordered hit and its first possible return."""

from functools import cache
from itertools import pairwise
import json
from math import pi
from pathlib import Path

import networkx as nx
import numpy as np

from ...dynamics import Sector
from ..row_26 import single_stop
from ..row_30 import waves

OUT = Path(__file__).with_suffix(".json")
E = (1939, 1937, 1948, 1942, 1943, 1941, 1949, 1946, 1969, 1980, 1974)
D = (1207, 1204, 1192, 1236)
PARKED = {0: -3, 1: -3, 2: -3, 3: -3, 4: 1}


@cache
def wiring():
    return waves.wiring(False)


@cache
def guide(mark=2):
    order = sorted(pairwise(E), key=wiring().__getitem__)
    # The lower's location determines all fields. Start it on the left.
    labels = dict.fromkeys(E, 1) | {E[0]: 5, E[1]: mark}
    s = Sector(order, labels, [-2] * len(order))
    assert np.ptp(s.electric) == 0
    x, y = np.array(
        [[E.index(s.owners[w.index(v)]) for w in s.words] for v in (5, mark)]
    )
    return s, x, y


def exterior():
    s = guide()[0]
    graph = nx.Graph(sorted(wiring()))
    for path in (E, D):
        graph.remove_edges_from(pairwise(path))
    demand = dict.fromkeys(graph, 0) | PARKED | dict.fromkeys(D, 1)
    demand.update(zip(s.owners, s.exterior, strict=True))
    rows = []
    for a, b in reversed(list(nx.bfs_edges(graph, 0, sort_neighbors=sorted))):
        if demand[b]:
            rows.append([b, a, demand[b]])
            demand[a] += demand[b]
    assert demand[0] == 0
    return rows


def run(s, v, start, n):
    # Suppress only a common electric phase.
    for step in range(start, start + n):
        for edge in s.layers[step % 2]:
            v = ((1 - 1j) * v + (1 + 1j) * v[s.swaps[edge]]) / 2
    return v


def edge_rate():
    indices, g = single_stop.d.marks.shape(1 / 960, 960)
    assert list(indices) == [359, 360, 361] and g[0] == g[2] == 0
    b = pi * float(g[1]) ** 2
    return b / (2 * (1 + b))


def trial(origin, lower, phase=1.0, tag=False):
    """E initially occupies the cell ending at origin. Lower amplitudes before A."""
    s, x, y = guide(3 if tag else 2)
    p = edge_rate()
    v = (
        np.sqrt(p / 2)
        * ((x == lower) + phase * (x == lower + 1))
        * np.isin(y, [origin - 1, origin])
    )
    v = run(s, v, 0, 1)
    if tag:
        # Swap 2 and 3 only at the sender. The other branches have no 3.
        v = v * (y == origin)

    def rate(z):
        return float(np.vdot(z, z).real)

    visits = []
    for h in range(1, min(5, len(E) - 1 - origin) + 1):
        before = run(s, v, 1, h - 1)
        after = run(s, before, h, 1)
        left = origin + h - 1
        arrived = after * (y == left)
        hit = arrived * (x == left + 1)

        def returned(z, h=h):
            return rate(run(s, z, h + 1, h - 1) * (y == origin))

        visits.append(
            dict(
                h=h,
                home=2 * h - 1,
                any_return=returned(arrived),
                meeting=rate(hit),
                paired_return=returned(hit),
                direct=rate(after * (y == left + 1)),
            )
        )
    return dict(
        origin=origin,
        sender=E[origin],
        lower=lower,
        phase=[float(phase.real), float(phase.imag)],
        marker=3 if tag else 2,
        visits=visits,
    )


def report():
    return dict(
        manifest_sha256=waves.step.PIN,
        guide=list(E),
        companion=list(D),
        priority=[[wiring()[e] for e in pairwise(path)] for path in (E, D)],
        exterior=exterior(),
        edge_probability=edge_rate(),
        centred=[trial(9 - 2 * d, 8) for d in range(1, 5)],
        moved=trial(1, 6),
        dark=trial(1, 6, 1j),
        bright=trial(1, 8, -1j),
        relabel=trial(1, 8, tag=True),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
