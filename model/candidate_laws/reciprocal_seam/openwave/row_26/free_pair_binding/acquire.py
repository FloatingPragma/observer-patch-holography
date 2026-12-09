"""Re-enrol the nine-owner ring, two stock donors per trial as needed, and local clock."""
from hashlib import sha256
from pathlib import Path
import json
import networkx as nx
import numpy as np

from ..guard_reconstruction.sphere_transfer import small_rows, services, SMALL
from ..signed_loop import DEFAULT

HERE = Path(__file__).resolve().parent


def acquire(archive):
    run = archive / "level2"
    owners, row = small_rows(archive, "level2")
    at = services(row)
    raw = (run / "material/electric.i8").read_bytes()
    manifest = json.loads((run / "manifest.json").read_bytes())
    assert sha256(raw).hexdigest() == manifest["files"]["level2/material/electric.i8"]["sha256"]
    electric = np.frombuffer(raw, dtype="i1").reshape(-1, 8)
    stocks = {i: (int(row(i)[1][1]), int(electric[i, 6])) for i in owners}
    saved = json.loads((HERE.parent / "stationary_source/receipt.json").read_text())
    ring = saved["small_closed_work"]["trials"][0]["rim_path"]
    graph = nx.Graph()
    graph.add_edges_from(sorted((i, j) for i in owners for j in at(i) if i < j))
    assert len(ring) == len(set(ring)) == 9
    ring_edges = list(zip(ring, ring[1:] + ring[:1]))
    assert all(graph.has_edge(i, j) for i, j in ring_edges)
    # No doubles on preparation paths. Full swaps along a path and back up to
    # its penultimate edge exchange the endpoints and restore the intervening stock.
    allowed = graph.subgraph([i for i in graph if stocks[i][0] != 2])
    excluded = set(ring)
    hand = next((i, j) for i, j in sorted(allowed.edges)
                if not {i, j} & excluded and {stocks[i], stocks[j]} == {(0, 0), (1, 0)})
    excluded.update(hand)
    paths = []
    for k, i in enumerate(ring):
        target = (0, 0) if k < 2 else (1, 0)
        if stocks[i] == target:
            continue
        candidates = nx.single_source_shortest_path(allowed, i)
        donor = min((j for j in candidates if j not in excluded and stocks[j] == target),
                    key=lambda j: (len(candidates[j]), j))
        paths.append(candidates[donor])
        excluded.add(donor)
    used = set(ring_edges + [hand])
    for path in paths:
        used.update(zip(path, path[1:]))
    edges = sorted({tuple(sorted(edge)) for edge in used})
    records = []
    stock_keys = sorted(set(i for i, j in edges) | set(j for i, j in edges))
    for i, j in edges:
        a, b = row(i)[0].index(j), row(j)[0].index(i)
        assert at(i)[j] == at(j)[i] > 0
        f = int(electric[i, a])
        assert f != -128 and f == -int(electric[j, b])
        records.append([i, j, a, b, at(i)[j], f])
    return dict(release=manifest["release"], manifest_sha256=SMALL["level2"], ring=ring,
                hand=list(hand), stocks=[[i, *stocks[i]] for i in stock_keys],
                seams=records, donor_paths=paths)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT)
    args = parser.parse_args()
    print(json.dumps(acquire(args.archive), indent=2))
