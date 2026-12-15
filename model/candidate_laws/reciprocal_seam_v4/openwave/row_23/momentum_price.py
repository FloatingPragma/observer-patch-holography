"""Recoil fringes and simultaneous two-probe prices on one mobile charge."""

from functools import lru_cache
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from . import cell_kick as cell
from ...dynamics import RATE

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12
PATH = cell.PATH
JUNCTION = 1270
PAIRS = ((1205, 1271), (1206, 1276))
ROUTES = tuple((left, *PATH, JUNCTION, right) for left, right in PAIRS)
AUX = (
    tuple((left, PATH[0]) for left, _ in PAIRS)
    + ((PATH[-1], JUNCTION),)
    + tuple((JUNCTION, right) for _, right in PAIRS)
)
TREE = tuple(pairwise(PATH)) + AUX
WINDOWS = ("100", "010", "001", "110", "111")
EXTRA = 0.002
RAYS = np.array([[1, 0], [0, 1], [1, 1], [1, 1j]]) / np.sqrt([[1], [1], [2], [2]])


@lru_cache(maxsize=1)
def book():
    links = cell.waves.wiring(False)
    base, _, _ = cell.guide(links, -1, [0] * 9)
    stock = dict.fromkeys(sum(TREE, ()), 0)
    stock.update({1205: 1, 1206: 2, PATH[2]: 5})
    fields = [base.fluxes[0][base.edges.index(e)] for e in TREE[:9]] + [
        1,
        1,
        -2,
        -1,
        -1,
    ]
    model = cell.Sector(TREE, stock, fields)
    assert all(links[e] == links[e[::-1]] > 0 for e in TREE)
    # Route the shared exterior separately in each remaining component.
    graph = nx.Graph(sorted(links))
    graph.remove_edges_from(TREE)
    demand = dict.fromkeys(graph, 0) | {1: 1}
    demand.update(zip(model.owners, model.exterior, strict=True))
    ext = {}
    for nodes in nx.connected_components(graph):
        root = min(nodes)
        for a, b in reversed(list(nx.bfs_edges(graph, root, sort_neighbors=sorted))):
            if demand[b]:
                ext[b, a] = demand[b]
                demand[a] += demand[b]
        assert demand[root] == 0
    return model, ext, [links[e] for e in TREE]


def exchange(model, ids, route):
    turns = [TREE.index(e) for e in pairwise(route)]
    for k in turns + turns[-2::-1]:
        ids = model.swaps[k, ids]
    return ids


def vertices(model):
    # Each list is ordered by the ten possible positions of the lower.
    home = np.array(
        [exchange(model, 0, PATH[i:3] if i < 2 else PATH[2 : i + 1]) for i in range(10)]
    )
    panels = [home]
    for route in ROUTES:
        old = panels[:]
        for ids in old:
            moved = exchange(model, ids, route)
            assert np.array_equal(exchange(model, moved, route), ids)
            panels.append(moved)
    return panels


def visit(model, ids, layer):
    h = np.diag(model.electric[ids])
    for k in layer:
        changed = model.swaps[k, ids]
        assert set(changed) == set(ids)
        h += RATE * (np.eye(10) - (changed[:, None] == ids))
    return expm(-1j * h)


def packed(rates):
    return np.rint(SCALE * np.asarray(rates)).astype(np.int64).tolist()


def records(flights):
    # Project only the central cell at the bright output. Keep all misses.
    ref = flights[0][4:6] @ RAYS.T
    brightness = [
        [np.sum(abs(ref + z * (x[4:6] @ RAYS.T)) ** 2, axis=0) / 4 for z in (1, -1j)]
        for x in flights[1:]
    ]
    return dict(
        fringe=packed([cell.fringe(x[:, 0]) for x in flights]),
        cell_pass=packed(
            [
                [np.sum(abs(x[j : j + 2] @ RAYS.T) ** 2, axis=0) for j in (4, 6)]
                for x in flights
            ]
        ),
        bright=packed(brightness),
    )


def estimate(panel):
    """Envelope phase per cell, relative central matrices, mutual responses."""
    a, b = (5 * np.asarray(panel["fringe"]) / SCALE - 1).T
    returns = 10 * np.array(panel["bright"]) / SCALE - 1
    x, y, p, q = (returns[:, 0] + 1j * returns[:, 1]).T
    u = 2 * p - x - y
    v = (2 * q - x - y) / 1j
    z = np.array([[x, (u + v) / 2], [(u - v) / 2, y]]).transpose(2, 0, 1)
    mixed = z[2] @ z[0].conj().T @ z[1].conj().T
    return np.angle(a + 1j * b), z, mixed


def read():
    model, ext, priority = book()
    panels = vertices(model)
    turns = [
        [visit(model, ids, range(layer, 9, 2)) for ids in panels] for layer in range(2)
    ]
    trials = []
    for k in (-1 / 6, 0.3):
        initial = np.column_stack([cell.launch(k, r) for r in RAYS[:2]])
        settings = []
        for window in WINDOWS:
            flights = []
            control = []
            for arm in range(4):
                x = initial
                phase = 0
                for count, bit in enumerate(window):
                    choice = arm if bit == "1" else 0
                    x = turns[count % 2][choice] @ x
                    # The passive stem is common to both displaced probes.
                    stem = {model.fluxes[i][11] for i in panels[choice]}
                    assert len(stem) == 1
                    phase += EXTRA * (-4 in stem)
                flights.append(x)
                control.append(np.exp(-1j * phase) * x)
            settings.append(
                dict(window=window, measured=records(flights), altered=records(control))
            )
        trials.append(
            dict(pitch=k, launch=packed(cell.fringe(initial[:, 0])), settings=settings)
        )
    return dict(
        release=cell.waves.step.s.RELEASE,
        level=4,
        seed=cell.waves.step.s.SEED,
        manifest_sha256=cell.waves.step.PIN,
        archive_sha256=cell.waves.step.DIGEST,
        tree=TREE,
        initial=model.fluxes[0],
        route=ROUTES,
        priority=priority,
        exterior=sorted([int(i), int(j), int(v)] for (i, j), v in ext.items()),
        unit=SCALE,
        trials=trials,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
