"""Find fully surveyed bridge paths on the pinned camera and specify the comparison."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess

import networkx as nx

from ..release_energy.chart import key
from ..weak_reactions.cascade import CAMERA, RUNS, local_rows, records

HERE = Path(__file__).resolve().parent
UPPERS = list(combinations(range(10), 5))
# Positive indices refer to lower indicators x0..x9. A negative entry
# means complement, encoded as -i-1. Each tuple specifies the shared length.
MAIN = [(0, 1, 2), (2, 3, 2), (5, 6, 3), (7, 8, 3), (9, 4, 2)]
PAIRS = [(9, -6, 1), (-10, 6, 1), (9, -8, 1), (-10, 8, 1)]
SINGLES = [(1, 2), (3, 2), (4, 2), (5, 1), (7, 1), (-7, 3), (-9, 3)]
SEED_PAIRS = [(0, 1), (2, 3), (5, 6), (7, 8)]


def perms():
    out = [list(range(9))]
    for block in [[0, 1, 2, 3, 4], [5, 6, 7, 8, 4]]:
        for order in [[0, 2, 1, 4, 3], [1, 3, 2, 4, 0]]:
            p = list(range(9))
            for i, j in enumerate(order):
                p[block[i]] = block[j]
            out.append(p)
    return out


def bit(x, i):
    return x[i] if i >= 0 else 1 - x[-1 - i]


def cluster_positions(x, kind, params):
    if kind == "single":
        i, length = params
        y = bit(x, i)
        return [1 - y] + [0] * (length - 1) + [y]
    i, j, length = params
    a, b = bit(x, i), bit(x, j)
    return [1 - a, 1 - b] + [0] * (length - 1) + [a, b]


def setup(args):
    data = (args.collider / CAMERA).read_bytes()
    history = json.loads((HERE.parent / "defect_histories/readings.json").read_bytes())
    src = json.loads((HERE.parent / "release_energy/survival.json").read_bytes())
    assert (
        sha256(data).hexdigest() == history["digests"]["camera"] == src["camera_sha256"]
    )
    assert history["manifests"] == RUNS == src["manifests"]
    source = src["cases"]["line_0_length_9"]["sites"]
    c = source[2]
    camera = json.loads(data)["nodes"]
    if args.archive:
        local_rows(args.archive, camera)
    rows = {r[0]: r for r in camera}
    g, *_ = records(camera)
    g = g.subgraph(nx.node_connected_component(g, c)).copy()
    dist = nx.single_source_shortest_path_length(g, c)
    arbor = nx.bfs_tree(g, c, sort_neighbors=sorted)
    border = {v for v in g if None in rows[v][4]}
    filled = nx.Graph(g)
    filled.add_edges_from((v, -1) for v in border)
    bridge = nx.Graph()
    bridge.add_edges_from(nx.bridges(filled))
    available = {}
    for component in nx.connected_components(bridge):
        roots = [
            v for v in component if v in border or filled.degree(v) != bridge.degree(v)
        ]
        if len(roots) != 1 or set(source) & component or -1 in component:
            continue
        root = roots[0]
        bare = component - {root}
        if root in border:
            continue
        # Only a single enrolled entrance to this entire finite tree.
        if any(v in border or not set(g[v]) <= component for v in bare):
            continue
        if not nx.is_tree(g.subgraph(component)):
            continue
        routes = nx.single_source_shortest_path(bridge, root)
        path = min(routes.values(), key=lambda z: (-len(z), z))
        assert all(arbor.has_edge(x, y) for x, y in zip(path, path[1:]))
        depth = len(path) - 1
        available.setdefault(depth, []).append(
            (dist[root], root, path, sorted(component - set(path)))
        )
    counts = {k: len(v) for k, v in sorted(available.items())}
    for depth in available:
        available[depth].sort()
    clusters = []
    tips = [None] * 10
    parents = [None] * 10
    used = set()
    for kind, table in (("main", MAIN), ("pair", PAIRS), ("single", SINGLES)):
        for params in table:
            L = params[-1] + (0 if kind == "single" else 2)
            distance, root, chain, side = available[L].pop(0)
            assert not set(chain + side) & used
            used.update(chain + side)
            if kind == "main":
                i, j, _ = params
                tips[i], tips[j] = chain[-2:]
                parents[i], parents[j] = chain[:2]
            clusters.append(
                dict(
                    kind=kind, params=params, distance=distance, chain=chain, side=side
                )
            )
    assert len(set(tips + parents)) == 20 and None not in tips
    assert not set(source) & used
    colours = sorted(
        (
            v
            for v in g
            if g.nodes[v]["opening"] in (1, 2, 3) and v not in used and v not in source
        ),
        key=lambda x: (dist[x], x),
    )[:75]
    assert len(colours) == 75
    guarded = set(source) | used
    block = guarded | set(colours) | {y for x in guarded for y in g[x]}
    assert all(None not in rows[x][4] for x in guarded)
    sites = {v for u in block for v in nx.shortest_path(arbor, c, u)}
    tree = list(nx.bfs_edges(arbor.subgraph(sites), c))
    edges = sorted(key(x, y) for x, y in g.subgraph(sites).edges)
    schedule = []
    for x, y in edges:
        if x in source and y in source and source.index(x) > source.index(y):
            x, y = y, x
        a = rows[x][4].index(y)
        b = rows[x][5][a]
        rank = g[x][y]["rank"]
        assert rows[y][4][b] == x and rows[y][5][b] == a
        assert rank == rows[x][7][a] == rows[y][7][b]
        assert rows[x][8][a] == -rows[y][8][b]
        if x in source or y in source:
            schedule.append((rank, x, y))
    assert all(g.has_edge(x, y) for x, y in zip(source, source[1:]))
    assert g.subgraph(source).number_of_edges() == 8
    return history, dict(
        source=source,
        home=c,
        clusters=clusters,
        counts=counts,
        colours=colours,
        tips=tips,
        parents=parents,
        tree=tree,
        edges=edges,
        schedule=sorted(schedule),
        permutations=perms(),
        words=UPPERS,
    )


def replay(args):
    history, layout = setup(args)
    native = json.loads(
        subprocess.check_output(
            ["node", HERE / "replay.mjs", args.collider],
            input=json.dumps(layout).encode(),
        )
    )
    assert all(native[k] == history["digests"][k] for k in ("reader", "wasm"))
    return history, layout, native


def cli():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    return parser.parse_args()


if __name__ == "__main__":
    history, layout = setup(cli())
    print(layout["counts"], len(layout["tree"]), len(layout["edges"]))
    for c in layout["clusters"]:
        print(c)
