"""Signed seam histories and local changes of detector coordinates."""

from .acquire import p
import numpy as np
import networkx as nx


def cycle(s, labels, sources):
    """Check that a change of spoke permutes every measured face."""
    spoke = sources[1:]
    mapping = {0: 0, **dict(zip(spoke, spoke[1:] + spoke[:1], strict=True))}
    for f in labels:
        ring = p.neighbours(s, f)
        dest = p.neighbours(s, mapping[f])
        k = next(i for i, a in enumerate(ring) if a in mapping)
        d = dest.index(mapping[ring[k]]) - k
        for j, v in enumerate(ring):
            target = dest[(j + d) % len(ring)]
            p.require(mapping.setdefault(v, target) == target, "Bad face transport")
    p.require({mapping[x] for x in labels} == set(labels), "Transport misses face")
    return {v: mapping[v] for v in labels}


def launches(s, sources, terms):
    """One lower single makes every requested loop and returns to its home."""
    paths = {f: [a for a, _ in p.rim(s, f)] for f in sources}
    reference = {f: p.circuits(s, f) for f in sources}
    graph = nx.Graph()
    for path in paths.values():
        graph.add_edges_from(zip(path, path[1:] + path[:1], strict=True))
    home = min(paths[0])
    parked = sorted(set(range(len(s.g))) - set(graph))[-3:]
    proof = []
    for indices in terms:
        places = [sources[j] for j in indices]
        start = min(set.intersection(*(set(paths[f]) for f in places)))
        access = nx.shortest_path(graph, home, start)
        for relative in (1, -1) if len(indices) == 2 else (1,):
            for direction in (1, -1):
                previous = np.full(len(s.g), 4)
                previous[home] = 5
                previous[parked] = [1, 2, 3]
                stocks = previous.copy()
                predicted = np.zeros(len(s.full.seams), dtype=int)
                actual = predicted.copy()
                tour = access.copy()
                for k, f in enumerate(places):
                    sign = direction * (relative if k else 1)
                    path = paths[f][::sign]
                    offset = path.index(start)
                    path = path[offset:] + path[:offset]
                    predicted += sign * reference[f]
                    tour += path[1:] + [start]
                tour += access[-2::-1] if len(access) > 1 else []
                for a, b in zip(tour[:-1], tour[1:], strict=True):
                    j = s.full.index[tuple(sorted((a, b)))]
                    t = p.swap_term(int(stocks[a]), int(stocks[b]))
                    stocks[a], stocks[b] = t.left, t.right
                    actual[j] += t.flux if a < b else -t.flux
                p.require(
                    np.array_equal(stocks, previous)
                    and np.array_equal(actual, predicted),
                    "Unrestored launch",
                )
                if direction == relative == 1:
                    proof.append(
                        dict(
                            faces=places,
                            access=access,
                            work_in_quarters=int(actual @ actual) // 9,
                        )
                    )
    return dict(home=home, parked=parked, rims=paths, preparations=proof)
