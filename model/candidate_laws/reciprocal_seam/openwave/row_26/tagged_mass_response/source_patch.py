"""Recover the enrolled neighbourhood of the tagged birth from the Level 202 face camera."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from . import measure


HERE = Path(__file__).resolve().parent
PATCH = HERE / "source-patch.json"
CAMERA_SHA256 = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"
PATCH_SHA256 = "90cf7baf8039ebff0d010eb3974f253c517916d56582efec5515a6cd8870484d"
RADIUS = 6


def neighbours(rows, owner):
    row = rows[owner]
    adjacent = []
    for port, (peer, back, word) in enumerate(zip(row[4], row[5], row[6], strict=True)):
        if peer is None:
            raise ValueError(f"Incomplete camera at interior owner {owner}")
        if word >> 4 == 3:
            continue
        other = rows[peer]
        if (other[4][back], other[5][back], other[8][back]) != (owner, port, -row[8][port]):
            raise ValueError(f"Unmatched seam at owner {owner}, port {port}")
        adjacent.append(peer)
    return adjacent


def neighbourhood(rows):
    # The five sharp stocks and every possible neutral starting point must be included.
    _, _, stocks = measure.stage.form(0)
    reached = {site for site, stock in stocks.items() if stock}
    reached.update((measure.ROOT, *neighbours(rows, measure.PARTNER)))
    frontier = reached.copy()
    graph = {}
    for _ in range(RADIUS):
        next_sites = set()
        for owner in sorted(frontier):
            graph[owner] = neighbours(rows, owner)
            next_sites.update(graph[owner])
        frontier = next_sites - reached
        reached.update(frontier)
    # The outermost words witness the reciprocal entries of the last interior layer.
    # Omitting them from the generator domain makes an overlong propagation fail.
    return graph, sorted(reached)


def extract(raw):
    if sha256(raw).hexdigest() != CAMERA_SHA256:
        raise ValueError("The supplied camera differs from the tagged weighing source")
    camera = json.loads(raw)
    if (camera["release"], camera["run"]) != (measure.RELEASE, measure.RUN):
        raise ValueError("Wrong release or run")
    rows = {r[0]: r for r in camera["nodes"]}
    _, reached = neighbourhood(rows)
    return {"release": measure.RELEASE, "run": measure.RUN, "camera_sha256": CAMERA_SHA256,
            "radius": RADIUS, "nodes": [rows[site] for site in reached]}


def load_sources():
    raw = PATCH.read_bytes()
    if sha256(raw).hexdigest() != PATCH_SHA256:
        raise ValueError("The retained source patch differs from the verified camera fragment")
    patch = json.loads(raw)
    if (patch["release"], patch["run"], patch["camera_sha256"], patch["radius"]) != (
        measure.RELEASE, measure.RUN, CAMERA_SHA256, RADIUS
    ):
        raise ValueError("Wrong source patch")
    rows = {r[0]: r for r in patch["nodes"]}
    graph, reached = neighbourhood(rows)
    if reached != [r[0] for r in patch["nodes"]]:
        raise ValueError("The source patch does not contain exactly the surveyed neighbourhood")
    if rows[measure.BIRTH][6][rows[measure.BIRTH][4].index(measure.PARTNER)] != 18:
        raise ValueError("The nominated pair does not match the recorded birth")
    variants = measure.prepare(rows, graph)
    targets = [measure.BIRTH, *sorted(set(graph[measure.ROOT]) - {measure.BIRTH})]
    return graph, variants, targets


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("camera", type=Path, help="Collider docs/LSS/data/player-electric/face.json")
    parser.add_argument("--write", action="store_true", help="replace the retained source fragment")
    args = parser.parse_args()
    cropped = extract(args.camera.read_bytes())
    if args.write:
        PATCH.write_bytes((json.dumps(cropped, separators=(",", ":")) + "\n").encode())
    elif cropped != json.loads(PATCH.read_bytes()):
        raise SystemExit("Local source patch differs from the identified Collider camera")
    graph, sources, targets = load_sources()
    print(f"{len(graph)} interior owners, {len(sources)} source settings, receivers {targets}")
