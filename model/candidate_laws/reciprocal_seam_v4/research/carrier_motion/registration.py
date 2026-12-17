"""All complete enrolled bridge components capable of spanning three directions."""

import hashlib
import json
from itertools import pairwise
from pathlib import Path

import networkx as nx
import numpy as np

from model.executable_model.carrier import CELL_SEAMS

from ..conformal_path.receiver import MOUNT, RELEASE, RUNS, SEED, digest

HERE = Path(__file__).resolve().parent
MANIFEST = {
    1: "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
    2: "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    3: "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
    4: "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
}
GUIDE = (152, 288, 291, 290, 153)


def source(level, mounted=False):
    idx = RUNS / "manifest.json"
    archive = json.loads(idx.read_bytes())
    assert archive["release"] == RELEASE
    row = next(r for r in archive["runs"] if r["level"] == level and r["seed"] == SEED)
    path = RUNS / row["archive"]
    assert digest(path) == row["archive_sha256"]
    if mounted:
        p = MOUNT / RELEASE / "observations" / f"level{level}" / "manifest.json"
        assert digest(p) == MANIFEST[level] and digest(p.parent / path.name) == digest(
            path
        )
        assert json.loads(p.read_bytes())["files"][f"level{level}/" + path.name][
            "sha256"
        ] == digest(path)
    with np.load(path, allow_pickle=False) as z:
        assert int(z["level"]) == level and int(z["seed"]) == SEED
        peer, back, ports, rows, words = [
            z[k]
            for k in (
                "neighbors",
                "reverse",
                "mouths",
                "primary_rows",
                "first_receipts",
            )
        ]
    assert np.all(peer[peer, back] == np.arange(len(rows))[:, None])
    assert hashlib.sha256(rows.tobytes()).hexdigest() == row["primary_rows_sha256"]
    offers = (rows[:, 7, None] >> np.arange(3)) & 1
    on = offers & offers[peer, back]
    priority = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    links = {
        (i, int(peer[i, h])): (int(ports[i, h]), int(priority[i, h]))
        for i, h in zip(*np.nonzero(on), strict=True)
    }
    links = {(int(i), j): data for (i, j), data in links.items()}
    assert all(links[j, i][1] == k > 0 for (i, j), (_, k) in links.items())
    graph = nx.Graph()
    graph.add_nodes_from(range(len(rows)))
    graph.add_edges_from(links)
    registered = graph.subgraph(nx.node_connected_component(graph, 0))
    assert set(registered) == set(np.flatnonzero(words[0] != 65535))
    info = {
        "level": level,
        "release": RELEASE,
        "seed": SEED,
        "archive_sha256": digest(path),
        "manifest_sha256": MANIFEST[level],
        "index_sha256": digest(idx),
    }
    return info, registered, links, words


def eigenframe():
    lap = 5 * np.eye(12)
    for i, j in CELL_SEAMS:
        lap[i, j] = lap[j, i] = -1
    costs, basis = np.linalg.eigh(lap / 2)
    assert np.isclose(costs, (5 - np.sqrt(5)) / 2).sum() == 3
    return 2 * basis[:, 1:4]


def scan(mounted=False):
    frame = eigenframe()
    surveys = []
    for level in sorted(MANIFEST):
        info, g, links, tags = source(level, mounted)
        bridges = nx.Graph()
        bridges.add_edges_from(nx.bridges(g))
        cases = []
        for owners in sorted(nx.connected_components(bridges), key=min):
            if len(owners) < 4:
                continue
            root = next(
                (i for i in sorted(owners) if bridges.degree(i) == 3), min(owners)
            )
            path = list(nx.bfs_edges(bridges, root, sort_neighbors=sorted))
            ports = np.array([(links[i, j][0], links[j, i][0]) for i, j in path])
            pair = (frame[ports[:, 0]] - frame[ports[:, 1]]) / 2
            sv = np.linalg.svd(pair, compute_uv=False)
            cases.append(
                {
                    "root": root,
                    "contacts": path,
                    "port_pairs": ports.tolist(),
                    "rank": int((sv > 1e-9).sum()),
                    "singular": sv.round(12).tolist(),
                }
            )
        info["bridges"] = bridges.number_of_edges()
        info["cases"] = cases
        if level == 2:
            assert nx.node_connected_component(bridges, 152) == set(GUIDE)
            assert all(bridges.has_edge(i, j) for i, j in pairwise(GUIDE))
            assert all(g.has_edge(i, 158) for i in [146, 159, 153])
            info["guide"] = {
                "names": GUIDE,
                "priorities": [links[e][1] for e in pairwise(GUIDE)],
                "mouths": [
                    (links[i, j][0], links[j, i][0]) for i, j in pairwise(GUIDE)
                ],
                "first_home_versions": (tags[np.ix_(GUIDE, GUIDE)] >> 4).tolist(),
                "tips": [int((tags[i, tags[i] != 65535] >> 4).max()) for i in GUIDE],
            }
        surveys.append(info)
    return surveys


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    print(json.dumps(scan(p.parse_args().mounted), indent=1))
