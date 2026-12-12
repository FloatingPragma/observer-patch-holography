"""The 63 distinct joint charge readings selected at one common delay."""

import json
from hashlib import sha256
from pathlib import Path

import networkx as nx
import numpy as np

from ....support import partitions
from ...pairs import chart
from ...routes import Meter, require, sharp_words, source

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "receipt.json"
SCALE = 10**11


def advance(E, B, C, corners):
    """Forward c2 step with each rounding error below one grid unit."""
    require(abs(E).max() < 10**16 and abs(B).max() < 10**16, "step range")
    B = B - (2 * (E @ C)) // corners
    E = E + (B @ C.T) // 3
    return E, B


def controls():
    data, g = source()
    c, k = chart(g)
    C = c.astype(np.int64)
    corners = np.array(k, dtype=np.int64)
    require(sum(k) == 240 and max(k) <= 29 and abs(C).sum(axis=1).max() == 2, "chart")
    r = data["positive"]
    rec = json.loads(SRC.read_bytes())["positive"]
    order = list(partitions(tuple(range(9))))[rec["partition"]]
    end = [rec["placement"][i] for i in order] + [9]
    edges = sorted(g.edges)
    tree = nx.bfs_tree(g, 13, sort_neighbors=sorted).to_undirected()
    assignments = rec["assignments"]
    launches = list(sharp_words(1))
    holder = {}
    words = {}
    movements = {}
    first = []
    later = []
    m = Meter(g)
    G = []
    T = []
    for i, j, opening, last in assignments:
        q = launches[j]
        sites = r["sites"][:]
        potentials = [sum(m.exact[a, t] * v for a, v in zip(sites, q)) for t in g]
        G.append([(potentials[a] - potentials[b]) * SCALE // m.den for a, b in edges])
        for group, buf in ((opening, first), (last, later)):
            pulse = [0] * 105
            require(len(set(sum(group, []))) == 2 * len(group), "disjoint booking")
            for a, b in group:
                by = dict(zip(sites, q))
                pulse[edges.index((a, b))] = by.get(b, 0) - by.get(a, 0)
                sites = [a if u == b else b if u == a else u for u in sites]
            buf.append(pulse)
        require(set(sites) == set(end) and sites[-1] == 9, "placement")
        perm = tuple(sites.index(a) for a in end)
        require(tuple(q[u] for u in perm) == launches[i], "terminal charge word")
        require(
            [u // 3 for u in perm if q[u] == 1] == [0, 0, 1, 1, 2, 2],
            "colour pair exchange",
        )
        holder[i] = j
        movements[i] = perm
        words[i] = launches[i]
        t = [0] * 105
        for u, z in zip(end, launches[i]):
            path = nx.shortest_path(tree, u, 13)
            for a, b in zip(path, path[1:]):
                t[edges.index(tuple(sorted((a, b))))] += z * (1 if a < b else -1)
        T.append(t)
    require(len(words) == 63 and sorted(words) == list(words), "distinct split records")
    E = np.array(first, dtype=np.int64) * SCALE
    B = np.zeros((len(words), 27), dtype=np.int64)
    for _ in range(rec["wait"]):
        E, B = advance(E, B, C, corners)
    E += np.array(G, dtype=np.int64) + SCALE * (np.array(later) - np.array(T))
    return (E, B, C, corners), (
        g,
        tree,
        edges,
        end,
        holder,
        movements,
        words,
        np.array(T),
    )


def steps():
    return sha256(SRC.read_bytes()).hexdigest()
