"""Two compensated end pairs on registered Level 1 paths."""

from itertools import pairwise
import json

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ... import source
from ...dynamics import Sector

# The four branches run from the left outside, left inside, right outside
# and right inside. Only the indicated prefix of each branch carries colour.
PATHS = (
    ((7, 6, 20, 78), ((4, 0, 16), (9, 37, 39), (79, 76, 22), (23, 21, 5))),
    ((4, 7, 6, 20, 78), ((0, 16, 12), (5, 2, 24), (37, 9, 11), (23, 21, 62))),
    ((0, 4, 8, 11, 10, 36), ((3, 1, 25), (7, 5, 2), (39, 37, 9), (13, 33, 74))),
    ((0, 4, 8, 11, 10, 36, 74), ((3, 1, 25), (7, 5, 2), (33, 13, 15), (39, 37, 9))),
)


def wiring(mounted=False):
    info = source.check_chart(mounted)
    runs = json.loads((source.RUNS / "manifest.json").read_bytes())["runs"]
    row = next(r for r in runs if r["level"] == 1 and r["seed"] == info["seed"])
    with np.load(source.RUNS / row["archive"], allow_pickle=False) as archive:
        raw = archive["primary_rows"]
        ports, _ = source.native_inputs(archive["neighbors"], archive["reverse"], raw)
    rank = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    links = {(i, j): int(rank[i, s]) for i, t in enumerate(ports) for s, j in t}
    for path, branches in PATHS:
        all_sites = path + sum(branches, ())
        assert len(set(all_sites)) == len(all_sites)
        roots = (path[0], path[1], path[-1], path[-2])
        for route in [path, *((a, *b) for a, b in zip(roots, branches, strict=True))]:
            for i, j in pairwise(route):
                assert links[i, j] == links[j, i] > 0
    return info, links


def book(links, route, k, *, right=None):
    """Check all electric records against the same six fixed colours."""
    path, branches = route
    right = k if right is None else right
    if k not in range(4) or right not in range(4):
        raise ValueError("Split three colours at each end")
    held = {}
    external = {}
    for start, count in ((0, k), (2, right)):
        outside, inside = branches[start:start + 2]
        roots = path[:2] if start == 0 else path[-1:-3:-1]
        colour = 1
        for anchor, branch in zip(roots, (outside[:count], inside[:3-count]), strict=True):
            for ix, (u, v) in enumerate(pairwise((anchor, *branch))):
                held[v] = colour
                colour += 1
                external[u, v] = ix - len(branch)
    assert sorted(held.values()) == [1, 1, 2, 2, 3, 3]

    # Orient both end links from outside to inside. The middle points right.
    ends = ((path[0], path[1]), (path[-1], path[-2]))
    middle = tuple(pairwise(path[1:-1]))
    fields = {e: 0 for e in middle} | {ends[0]: k-3, ends[1]: right-3}
    order = tuple(sorted(fields, key=links.__getitem__))
    start = {i: 5 if i in (path[0], path[-1]) else 0 for i in path}
    sector = Sector(order, start, [fields[e] for e in order])
    active = {order[j] for j in sector.layers[0]}
    assert set(ends) <= active and middle[0] not in active and middle[-1] not in active
    for word, flux in zip(sector.words, sector.fluxes, strict=True):
        labels = held | dict(zip(sector.owners, word, strict=True))
        readings = external | dict(zip(order, flux, strict=True))
        outward = dict.fromkeys(labels, 0)
        for (u, v), value in readings.items():
            outward[u] += value
            outward[v] -= value
        assert outward == {i: CHARGE_THIRDS[v] for i, v in labels.items()}
    return sector


def at(sector, *lower):
    """Index a report by the two negative holders."""
    word = tuple(5 if i in lower else 0 for i in sector.owners)
    return sector.words.index(word)
