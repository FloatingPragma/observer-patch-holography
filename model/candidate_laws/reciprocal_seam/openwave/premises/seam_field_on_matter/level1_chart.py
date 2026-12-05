"""The complete Level 1 sphere of the registered run (80 owners), read from the archived run.

Wiring, enrollment, home loads, service ranks and strict decisions come from
model/candidate_laws/reciprocal_seam/runs/level1-seed2026120113.npz through the registered reader
engine.native_inputs. The field chart is a declaration of this test: every enrolled gateway is a seam and every
closed route of five or six enrolled gateways is a face. The Level 202 charts of the research record use every
simple cycle of six enrolled seams; on a complete sphere the twelve five-cycles close the same way.
"""
import os
import sys
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

from alternatives import Chart  # noqa: E402
from model.candidate_laws.reciprocal_seam.engine import native_inputs  # noqa: E402
from result_file import ARCHIVE, MANIFEST, digest  # noqa: E402

ARCHIVE_SHA256 = "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"
MANIFEST_SHA256 = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"


def closed_routes(adjacency, longest=6):
    """Every simple closed route of at most `longest` seams, once, from its lowest owner towards its lower
    neighbour."""
    found = set()
    for origin in sorted(adjacency):
        def walk(path):
            for nxt in sorted(adjacency[path[-1]]):
                if nxt == origin and len(path) >= 3:
                    route = tuple(path)
                    if route[1] > route[-1]:
                        route = (route[0],) + tuple(reversed(route[1:]))
                    found.add(route)
                elif nxt > origin and nxt not in path and len(path) < longest:
                    walk(path + [nxt])
        walk([origin])
    return sorted(found, key=lambda r: (len(r), r))


def load():
    assert digest(ROOT / ARCHIVE) == ARCHIVE_SHA256, "different Level 1 archive"
    assert digest(ROOT / MANIFEST) == MANIFEST_SHA256, "different run manifest"
    with np.load(ROOT / ARCHIVE, allow_pickle=False) as archive:
        graph, reverse, rows = archive["neighbors"], archive["reverse"], archive["primary_rows"]
        electric = archive["electric"].astype(int)
    ports, loads = native_inputs(graph, reverse, rows)
    owners = len(loads)
    decisions = rows[:, 4:7] >> 4
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    adjacency = {i: {peer for _, peer in row} for i, row in enumerate(ports)}
    services = []
    for i, row in enumerate(ports):
        for slot, peer in row:
            if i < peer:
                back = int(reverse[i, slot])
                services.append({
                    "rank": int(depth[i, slot]), "a": i, "b": peer, "strict": int(decisions[i, slot]) == 1,
                    "loads": (int(rows[i, 4 + slot]) & 3, (int(rows[i, 4 + slot]) >> 2) & 3),
                    "archived_outward": (int(electric[i, slot]), int(electric[peer, back])),
                })
    services.sort(key=lambda s: (s["rank"], s["a"], s["b"]))
    faces = closed_routes(adjacency)
    edges = sorted((s["a"], s["b"]) for s in services)
    chart = Chart(range(owners), edges, faces)
    on_face = {tuple(sorted((a, b))) for f in faces for a, b in zip(f, f[1:] + f[:1])}
    return {
        "chart": chart, "loads": loads, "services": services, "faces": faces,
        "face_free_seams": [e for e in chart.edges if e not in on_face],
        "electric": electric, "adjacency": adjacency,
    }


def smallest_route(level1):
    """The shortest enrolled closed route that contains the lowest owner key. The rule is fixed before any
    reading."""
    shortest = min(len(f) for f in level1["faces"])
    candidates = [f for f in level1["faces"] if len(f) == shortest]
    return min(candidates, key=lambda f: (min(f), f))
