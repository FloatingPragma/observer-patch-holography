"""Replay a sharp archived outcome on its own three enrolled links."""

from itertools import pairwise, product
from math import comb

import networkx as nx
import numpy as np

from .....reciprocal_seam.electric import primary_comparisons
from ....dynamics import Sector
from ....research.free_records.box import cli
from ...row_30 import waves
from . import one_count, opening


def windows(links, data):
    """Enumerate each directed vacancy to double and every later neutral flank."""
    graph, reverse, raw, electric = (data[key] for key in
                                       ("neighbors", "reverse", "primary_rows", "electric"))
    totals, ports, loads = primary_comparisons(graph, reverse, raw)
    strict = (raw[:, 4:7] >> 4) == 1
    ends = np.nonzero(strict)
    events, rows, tested = [], [], 0
    for i, s in zip(*ends, strict=True):
        if loads[i]:
            continue
        a, b = int(i), int(graph[i, s])
        back = int(reverse[i, s])
        assert loads[b] == 2 and strict[b, back]
        move = int(electric[i, s])
        assert move in (-3, 0) and electric[b, back] == -move
        assert list(electric[[a, b], 5]) == [0, -3]
        assert list(electric[[a, b], 6]) == [move, -3-move]
        events.append((a, b, move))
        for (_, left), (_, right) in product(ports[a], ports[b]):
            path = [left, a, b, right]
            if len(set(path)) < 4:
                continue
            ranks = [links[e] for e in pairwise(path)]
            if ranks[1] >= min(ranks[0], ranks[2]):
                continue
            tested += 1
            if any(strict[j].any() or loads[j] > 1 or electric[j, 5] != 0
                   for j in (left, right)):
                continue
            rows.append(dict(path=path, ranks=ranks, change=move,
                             loads=[loads[j] for j in path]))
    assert len(events) == totals["strict_seams"]
    return events, dict(strict=len(events), later_flanks=tested, windows=rows)


def route(graph, path, f):
    """One common exterior with the Row 30 colour holds. No added stocks."""
    outside = graph.copy()
    outside.remove_edges_from(pairwise(path))
    # Fix the lower at the first site. Moving it updates the internal cuts.
    need = dict.fromkeys(outside, 0)
    need.update({1: 1, 2: 1, 3: 1, path[0]: -3})
    for j, (a, b) in enumerate(pairwise(path)):
        field = f if j == 1 else -3-f
        need[a] -= field
        need[b] += field
    residual = [sum(need[i] for i in component)
                for component in nx.connected_components(outside)]
    if any(residual):
        return None, sorted(x for x in residual if x)
    fixed = {}
    for component in nx.connected_components(outside):
        if not any(need[i] for i in component):
            continue
        for parent, child in reversed(list(nx.bfs_edges(outside, min(component),
                                                         sort_neighbors=sorted))):
            if need[child]:
                fixed[child, parent] = need[child]
                need[parent] += need[child]
                need[child] = 0
    assert not any(need.values())
    return fixed, []


def replay(row, links, fixed, f):
    path = row["path"]
    # Preserve the recorded charge orientation, including the reciprocal write.
    x = 1 if row["change"] else 2
    labels = [4*n for n in row["loads"]]
    labels[1:3] = [5, 4] if x == 1 else [4, 5]
    contact = tuple(path[1:3])
    field = dict(zip(pairwise(path), [-f, f+3+row["change"], -3-f], strict=True))
    edges = sorted(field, key=links.__getitem__)
    s = Sector(edges, dict(zip(path, labels, strict=True)), [field[e] for e in edges])
    assert edges[0] == contact and s.layers == ((0,), (1, 2))
    loc = np.array([path.index(s.owners[w.index(5)]) for w in s.words])
    for pos, flux in zip(loc, s.fluxes, strict=True):
        balance = {}
        for (u, v), q in (fixed | dict(zip(edges, flux, strict=True))).items():
            assert links[u, v] == links[v, u] > 0
            balance[u] = balance.get(u, 0) + q
            balance[v] = balance.get(v, 0) - q
        assert {k: v for k, v in balance.items() if v} == {1: 1, 2: 1, 3: 1, path[pos]: -3}
    first = s.evolve(1)
    odd = float(np.linalg.norm(first-first[s.swaps[0]])**2/4)
    one = s.evolve(2)
    out = float(np.linalg.norm(one[(loc == 0) | (loc == 3)])**2)
    # Opposite internal position on the alternating carrier at the second stop.
    # The upper orders are compared coherently, with misses counted.
    sign = np.array([-1, 1, 1, -1])
    other = (loc % 2) != (x % 2)
    orders = comb(3, labels.count(4))
    assert len(one) == 4*orders
    crossed = float(abs(sign[loc[other]] @ one[other])**2/(2*orders))
    return dict(odd=odd, out=out, orders=orders, opposite=crossed)


def read(mounted=False):
    links = waves.wiring(mounted)
    graph = nx.Graph(links.keys())
    with np.load(waves.step.s.RUNS / "level4-seed2026120113.npz") as data:
        events, result = windows(links, data)
    result["one_count"] = one_count.summarize(links, events)
    for row in result["windows"]:
        readings = []
        for f in opening.FIELDS:
            fixed, residual = route(graph, row["path"], f)
            if residual:
                readings.append(dict(field=f, component_sums=residual))
            else:
                readings.append(dict(field=f, **replay(row, links, fixed, f)))
        row["copies"] = readings
    return dict(release=waves.step.s.RELEASE, archive_sha256=waves.step.DIGEST,
                manifest_sha256=waves.step.PIN, seed=waves.step.s.SEED, level=4,
                **result, electron_rest_energy=None)


if __name__ == "__main__":
    cli(read, __file__)
