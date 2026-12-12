"""Extract the five-site apparatus from reciprocal enrolments, never from target masses."""

import argparse
import hashlib
import json
from pathlib import Path

import networkx as nx

from ..row_13.released_field.frozen_aperture import Aperture

PATH = [1569393264, 1569393220, 1569393544, 1569393547, 1569393545]
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def survey(run):
    digest = hashlib.sha256((run / "manifest.json").read_bytes()).hexdigest()
    if digest != MANIFEST:
        raise ValueError("Wrong Level 202 release")
    archive = Aperture(run)
    centre = PATH[2]
    graph, _ = archive.graph([centre], 6)
    owners = sorted(graph)
    index = dict(zip(owners, archive.ids.searchsorted(owners), strict=True))
    loads = {a: int(archive.rows[i, 0]) for a, i in index.items()}
    assert [loads[a] for a in PATH] == [0, 2, 0, 2, 0]
    distance = nx.single_source_shortest_path_length(graph, centre)
    positives = [a for a in owners if archive.electric[index[a], 5] == 1]
    refs = sorted(positives, key=lambda a: (distance[a], a))[:9]
    assert len(refs) == 9 and all(loads[a] == 1 and distance[a] < 6 for a in refs)
    edges = sorted(sorted(e) for e in graph.edges)
    # Retain the enrolled links needed by the opening, guards and comparison.
    ordered = nx.Graph(edges)
    tree = nx.bfs_tree(ordered, centre, sort_neighbors=sorted)
    paths = [nx.shortest_path(tree, centre, a) for a in refs]
    spine = list(zip(PATH, PATH[1:]))
    assert all(tree.has_edge(a, b) or tree.has_edge(b, a) for a, b in spine)
    ordered.remove_edges_from(spine)
    loops = [[a] + nx.shortest_path(ordered, b, a) for a, b in spine]
    schedule = []
    for a, b in edges:
        if a not in PATH and b not in PATH:
            continue
        if a in PATH and b in PATH and PATH.index(a) > PATH.index(b):
            a, b = b, a
        i, j = index[a], index[b]
        s = list(archive.nbr[i]).index(j)
        offset = 8 + 2 * s
        rank = int.from_bytes(archive.rows[i, offset : offset + 2].tobytes(), "little")
        schedule.append([rank, a, b, s, int(archive.back[i, s])])
    assert len(set(r[0] for r in schedule)) == len(schedule) == 11
    return dict(
        manifest_sha256=digest,
        path=PATH,
        reference_routes=paths,
        loops=loops,
        schedule=sorted(schedule),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    print(json.dumps(survey(parser.parse_args().run), indent=2))
