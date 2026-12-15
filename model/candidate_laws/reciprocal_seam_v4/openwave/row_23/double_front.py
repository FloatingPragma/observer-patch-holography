"""One end occupancy tests coherence transferred across the central electric cut."""

import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from . import pair_kick as pair

OUT = Path(__file__).with_suffix(".json")
DOSES = (-27, -18, -9, 0, 9, 18, 27)
LAST = 16
CIRCUIT = (3031, 3030, 3036, 3039, 3037, 3029, 3031)


def apparatus():
    links = pair.c.waves.wiring(False)
    path, edges = pair.PATH, pair.EDGES
    order = sorted(edges, key=links.__getitem__)
    labels = dict.fromkeys(path, 0) | {path[4]: 1, path[5]: 2}
    flux = {e: int(j >= 4) + int(j >= 5) - 1 for j, e in enumerate(edges)}
    sector = pair.Sector(order, labels, [flux[e] for e in order])
    assert [set(order[k] for k in row) for row in sector.layers] == [
        set(edges[::2]),
        set(edges[1::2]),
    ]
    graph = nx.Graph(sorted(links))
    graph.remove_edges_from(edges)
    assert all(graph.has_edge(a, b) for a, b in zip(CIRCUIT[1:], CIRCUIT[2:]))
    demand = dict.fromkeys(graph, 0) | {1: -3, 2: 1}
    demand.update(zip(sector.owners, sector.exterior, strict=True))
    external = []
    for a, b in reversed(list(nx.bfs_edges(graph, 0, sort_neighbors=sorted))):
        if demand[b]:
            external.append((b, a, demand[b]))
            demand[a] += demand[b]
    assert demand[0] == 0
    return sector, external


def branch(s, x, y):
    """Two placements of the colour names with a relative minus."""
    i, j = [s.owners.index(pair.PATH[k]) for k in (x, y)]
    return np.array(
        [int(w[i] == 1 and w[j] == 2) - int(w[i] == 2 and w[j] == 1) for w in s.words]
    ) / np.sqrt(2)


def tape(s, second, additive=False):
    """Keep the same booked phase even for the independent-motion control."""
    j, e = s.owners.index(pair.PATH[0]), s.edges.index(pair.EDGES[5])
    hit = np.array([w[j] != 0 for w in s.words])
    field = np.array(s.fluxes)[:, e]
    action = np.zeros(len(s.words))
    if additive:
        # Deterministic site phases that vary with position.
        action = (
            np.array(
                [sum((k - 3) ** 2 for k, v in enumerate(w) if v) / 108 for w in s.words]
            )
            - s.electric
        )
    turns = [expm(-1j * (s._generator(layer) + np.diag(action))) for layer in s.layers]
    v = (branch(s, 4, 5) + branch(s, *second)) / np.sqrt(2)
    kick = (field[:, None] + np.array(DOSES)) ** 2 - field[:, None] ** 2
    # Edge 5 waits during A. Its price correction commutes with all A turns.
    state = v[:, None] * np.exp(-1j * kick / 108)
    yes = []
    for n in range(LAST):
        state = turns[n % 2] @ state
        yes.append(np.sum(abs(state[hit]) ** 2, axis=0))
    return np.array(yes)


def odd(yes):
    return (yes[:, 2::-1] - yes[:, 4:]) / 2


def bands(yes):
    n = np.arange(1, LAST + 1)
    return np.exp(-2j * np.pi * np.outer([1, 2, 4], n) / LAST) @ odd(yes) / LAST


def report():
    s, _ = apparatus()
    double = tape(s, (6, 7))
    single = tape(s, (4, 6))
    control = tape(s, (6, 7), additive=True)
    f = bands(double)
    x = (f[:, 1] / (2 * f[:, 0])).real
    return dict(
        scope="Simulated end probabilities. Two colours in the antisymmetric channel.",
        holders=pair.PATH,
        circuit=CIRCUIT,
        doses=DOSES,
        double=double.round(13).tolist(),
        single=single.round(13).tolist(),
        additive=control.round(13).tolist(),
        frequency_number=[1, 2, 4],
        magnitudes=np.abs(f).tolist(),
        chi=(np.arccos(x) / 36).tolist(),
        held=np.abs((4 * x * x - 1) * f[:, 0] - f[:, 2]).tolist(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
