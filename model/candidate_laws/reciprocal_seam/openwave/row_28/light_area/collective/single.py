"""One balanced transfer determines every measured face coefficient."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx

from . import pilot

SOURCE = 1597151106, pilot.HOME
EPS = Q(1, 10**24)


def decoder(cols, movie):
    """Use only the orientation list, the known initial write and signed means."""
    sides = pilot.signs(cols)
    graph = nx.Graph()
    for e, r in sorted(sides.items()):
        if len(r) == 2:
            i, j = sorted(r)
            assert r[i] == -r[j]
            if not graph.has_edge(i, j):
                graph.add_edge(i, j, seam=e)
    assert len(graph) == len(cols) and nx.is_connected(graph)
    assert movie[0] == {SOURCE: -1}
    # The neighbouring face at this detector is silent at launch.
    anchor = min(sides[SOURCE])
    a = min(
        e
        for e in cols[anchor]
        if len(sides[e]) == 2 and len(sides[SOURCE].keys() & sides[e].keys()) == 1
    )
    scale = movie[1][a] * cols[anchor][SOURCE] * cols[anchor][a]
    assert scale > 0
    tree = list(nx.bfs_edges(graph, anchor, sort_neighbors=sorted))
    maxhop = max(nx.single_source_shortest_path_length(graph, anchor).values())
    degree = max(map(len, cols))
    summary = []
    seen = {}
    peak = Q(0)
    smallest = None
    off_tree = 0
    for t, (now, nxt) in enumerate(zip(movie, movie[1:])):
        prev = movie[max(0, t - 1)]
        rim = [sum(w * now.get(e, 0) for e, w in col.items()) for col in cols]

        def difference(e):
            return nxt.get(e, 0) - 2 * now.get(e, 0) + prev.get(e, 0)

        peak = max(peak, abs(rim[anchor]))
        # The second differences give an oriented difference of k_i y_i.
        z = {anchor: scale * rim[anchor]}
        for u, v in tree:
            e = graph[u][v]["seam"]
            z[v] = z[u] + difference(e) * cols[u][e]
        for e, r in sides.items():
            if len(r) == 2:
                assert difference(e) == -sum(s * z[i] for i, s in r.items())
        off_tree += graph.number_of_edges() - len(tree)
        first = []
        for i, y in enumerate(rim):
            if not y:
                assert not z[i]
                continue
            k = Q(z[i], y)
            assert k > 0
            if i in seen:
                assert k == seen[i]
                continue
            seen[i] = k
            first.append(i)
            if smallest is None or abs(y) < smallest:
                smallest = abs(y)
        area = sum(1 / seen[i] for i in first)
        summary.append([t, len(first), str(area), str(min(abs(rim[i]) for i in first))])
    # Bound worst error on the first detectable response at each new face.
    err = degree * EPS
    assert 2 * err < smallest
    assert max(seen.values()) == scale
    deviation = (4 * maxhop * EPS + EPS * (peak + err) + 2 * scale * err) / (
        smallest - err
    )
    relative = deviation / min(seen.values())
    assert relative < Q(1, 1000)
    return seen, dict(
        anchor=anchor,
        detector=list(a),
        first_read=str(movie[1][a]),
        step_over_weight=str(scale),
        tree_radius=maxhop,
        max_rim=degree,
        anchor_peak=str(peak),
        off_tree_pairs=off_tree,
        arrivals=summary,
        smallest_first=str(smallest),
        epsilon=str(EPS),
        absolute_error=str(deviation),
        relative_error=str(relative),
    )


def observation(data):
    src, cols, n, depth, _, _, graph, _, _ = data
    path, held, d = pilot.book(graph, SOURCE)
    sides = pilot.signs(cols)
    assert max(depth[i] for i in sides[SOURCE]) == 1
    # An unseen face can contribute at t=13 only on an edge with an unseen side.
    movie = [d, *pilot.direct(cols, n, d, 13)]
    for x in movie[:12]:
        assert all(len(sides[e]) == 2 for e in x)
    movie[-1] = {e: v for e, v in movie[-1].items() if len(sides[e]) == 2}
    recovered, info = decoder(cols, movie)
    assert len(recovered) == 1059 and all(
        recovered[i] * n[i] == Q(2, 3) for i in recovered
    )
    # The recovered coefficients predict a second source and its free response.
    # Use the next link at home, with all other stocks parked on a fresh copy.
    control = min(e for e in sides if pilot.HOME in e and e != SOURCE)
    path2, held2, d2 = pilot.book(graph, control)
    prev = active = d2
    check = []
    for t, observed in enumerate(pilot.direct(cols, n, d2, 12), 1):
        assert all(len(sides[e]) == 2 for e in active)
        p = pilot.predict(cols, recovered, active)
        prev, active = (
            active,
            {
                e: z
                for e in p.keys() | active.keys() | prev.keys()
                if (z := p.get(e, 0) + active.get(e, 0) - prev.get(e, 0))
            },
        )
        assert active == observed
        check.append([t, len(active), str(active.get(control, 0))])
    gen = sha256()
    for x in movie:
        for e, y in sorted(x.items()):
            gen.update(f"{e[0]} {e[1]} {y}\n".encode())
        gen.update(b"\n")
    return recovered, dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports_sha256=src["ports_sha256"],
        source=path,
        held=held,
        means_sha256=gen.hexdigest(),
        inversion=info,
        inferred_weight=str(sum(1 / v for v in recovered.values()) / 9),
        second=dict(source=path2, held=held2, matched=check),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(observation(pilot.geometry(ap.parse_args().mounted))[1], indent=2))
