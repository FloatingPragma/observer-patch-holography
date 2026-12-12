"""A bounded face survey. Read the reciprocal slots and service records before winding."""

import argparse
from collections import deque
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LAUNCH = HERE.parent / "central_capacity/readings.json"
PRIOR = json.loads(LAUNCH.read_text())
SOURCE = PRIOR["faces"]
START = PRIOR["reader_seams"][0][0]
DEPTH = 4


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def acquire(run):
    name = run.name
    assert digest(run / "manifest.json") == PRIOR["manifests_sha256"][name]
    manifest = json.loads((run / "manifest.json").read_text())
    assert manifest["release"] == "20261203-electric-seams-v1"
    folder = run / "material"
    assert (
        digest(folder / "geometry.json")
        == manifest["files"][name + "/material/geometry.json"]["sha256"]
    )
    geom = json.loads((folder / "geometry.json").read_text())
    n = geom["owners"]

    def read(file, dtype, width):
        path = folder / file
        assert (
            path.stat().st_size
            == manifest["files"][name + "/material/" + file]["bytes"]
        )
        return np.memmap(path, mode="r", dtype=dtype, shape=(n, width))

    keys = read("keys.u64", "<u8", 1).reshape(-1)
    peers = read("neighbors.u32", "<u4", 3)
    back = read("reverse.u8", "u1", 3)
    rows = read("rows.u8", "u1", 48)
    core = read("core-mask.u8", "u1", 1)
    home = geom["center_index"]
    assert int(keys[home]) == START == int(geom["center"]) - int(geom["address_base"])
    locations = {START: home}
    seen = {}

    def visit(u):
        if u not in locations:
            locations[u] = int(np.searchsorted(keys, u))
        i = locations[u]
        assert keys[i] == u and core[i, 0] and rows[i, 47]
        info = []
        for slot, j in enumerate(peers[i]):
            assert j < n
            s = int(back[i, slot])
            v = int(keys[j])
            assert peers[j, s] == i and back[j, s] == slot
            assert core[j, 0] and rows[j, 47]
            opened = int(rows[i, 4 + slot]) >> 4
            assert opened in (0, 1, 3) and opened == int(rows[j, 4 + s]) >> 4
            assert (opened != 3) == bool(
                int(rows[i, 7]) & (1 << slot) and int(rows[j, 7]) & (1 << s)
            )
            assert locations.setdefault(v, int(j)) == j
            info.append([v, s, opened])
        seen[u] = info
        assert len(seen) < 4096
        return info

    chart(visit)
    return [[a, seen[a]] for a in sorted(seen)]


def chart(read):
    """Build merged faces by filling all unoffered joins before crossing another rim."""
    owners = {}
    owner_to_face = {}
    faces = []

    def row(u):
        if u not in owners:
            owners[u] = read(u)
        return owners[u]

    def mate(edge):
        u, s = edge
        v, t, status = row(u)[s]
        assert list(row(v)[t]) == [u, s, status]
        return v, t

    def face(first):
        if first in owner_to_face:
            return owner_to_face[first]
        idx = len(faces)
        boundary = []
        corners = 0
        pending = [first]
        while pending:
            d = pending.pop()
            if d in owner_to_face:
                assert owner_to_face[d] == idx
                continue
            u, s = d
            owner_to_face[d] = idx
            v, t = mate(d)
            pending.append((v, (t + 1) % 3))
            corners += 1
            if row(u)[s][2] == 3:
                pending.append((v, t))
            else:
                boundary.append(d)
        faces.append([corners, sorted(boundary)])
        return idx

    for i, ring in enumerate(SOURCE):
        for u, v in zip(ring, ring[1:] + ring[:1], strict=True):
            d = (u, next(t for t in range(3) if row(u)[t][0] == v))
            assert row(u)[d[1]][2] != 3
            assert face(d) == i
        assert faces[i][0] == 6
    # For a return after k records, a path using n more faces than the
    # outward depth must also take n steps to get back.
    distances = {0: 0, 2: 0}
    todo = deque([0, 2])
    while todo:
        i = todo.popleft()
        if distances[i] == DEPTH:
            continue
        for dart in faces[i][1]:
            j = face(mate(dart))
            if j not in distances:
                distances[j] = distances[i] + 1
                todo.append(j)
    assert distances.keys() == set(range(len(faces)))
    # Only retain components connected to the observation point by enrolled
    # seams. A sealed island is tested on every port before dropping it.
    reached = {START}
    todo = deque([START])
    while todo:
        u = todo.popleft()
        for v, _, status in owners[u]:
            if status != 3 and v in owners and v not in reached:
                reached.add(v)
                todo.append(v)
    isolated = set()
    for _, darts in faces:
        for u, _ in darts:
            if u not in reached and u not in isolated:
                todo = deque([u])
                isolated.add(u)
                while todo:
                    for v, _, status in row(todo.popleft()):
                        if status != 3 and v not in isolated:
                            assert v not in reached
                            isolated.add(v)
                            todo.append(v)
    assert set(SOURCE[0] + SOURCE[1] + SOURCE[2]) <= reached
    cols = []
    for count, darts in faces:
        col = {}
        for u, s in darts:
            if u not in reached:
                continue
            v = row(u)[s][0]
            assert v in reached
            seam = min(u, v), max(u, v)
            col[seam] = col.get(seam, 0) + (1 if u < v else -1)
        col = {k: v for k, v in col.items() if v}
        assert all(abs(v) == 1 for v in col.values())
        divergence = {}
        for (u, v), k in col.items():
            divergence[u] = divergence.get(u, 0) + k
            divergence[v] = divergence.get(v, 0) - k
        assert not any(divergence.values())
        cols.append(col)
    return cols, [c for c, _ in faces], list(map(distances.get, range(len(faces))))


def restore():
    archive = json.loads((HERE / "ports.json").read_text())
    assert archive["prior_sha256"] == digest(LAUNCH)
    assert archive["manifests"] == PRIOR["manifests_sha256"]
    return chart(dict(archive["rows"]).__getitem__)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("archive", type=Path)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    first, second = [acquire(args.archive / r) for r in PRIOR["manifests_sha256"]]
    assert first == second
    obj = {
        "prior_sha256": digest(LAUNCH),
        "manifests": PRIOR["manifests_sha256"],
        "rows": first,
    }
    out = HERE / "ports.json"
    if args.create:
        with out.open("x") as f:
            f.write(json.dumps(obj, separators=(",", ":")) + "\n")
    assert json.loads(out.read_text()) == obj
    print(len(first), len(restore()[0]))
