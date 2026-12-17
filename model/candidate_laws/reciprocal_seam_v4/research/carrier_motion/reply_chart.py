"""Face pulse network around the Level 202 receiver using local enrolments.

The chart is built from cyclic gateway order and comparisons of ballots.
Only the finite backward cones of the two receiving teams are used.
"""

import argparse
import hashlib
import io
import json
from types import SimpleNamespace

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components, dijkstra

from . import slice as survey
from .registration import HERE

SOURCE = HERE / "reply_chart.npz"
META = HERE / "reply_chart.json"
RADIUS = 252


def sha(data):
    return {k: hashlib.sha256(a.tobytes()).hexdigest() for k, a in data.items()}


def extract():
    src, keys, nodes, root, _, _, adj, back, ports, vote, rows = survey.read_inputs(
        survey.BASE
    )
    # Include every neighbouring owner even if a ballot failed. A chart
    # face can encompass closed seams. Never use native distance as time.
    distance = np.full(len(keys), -1, np.int16)
    distance[root] = 0
    ring = np.array([root])
    for t in range(1, RADIUS + 1):
        near = np.unique(adj[ring])
        assert near[-1] < len(keys)
        ring = near[distance[near] < 0]
        assert len(ring)
        distance[ring] = t
    ix = np.flatnonzero(distance >= 0)
    reverse = np.full(len(keys), -1, np.int32)
    reverse[ix] = np.arange(len(ix))
    live = np.zeros(len(keys), bool)
    live[nodes] = True
    p = adj[ix].copy()
    slots = back[ix]
    assert p.max() < len(keys) and slots.max() < 3
    assert np.all(adj[p, slots] == ix[:, None])
    assert np.all(back[p, slots] == np.arange(3))
    assert (distance[ix][reverse[p].min(axis=1) < 0] == RADIUS).all()
    ok = ((vote[ix, None] >> np.arange(3)) & (vote[p] >> slots) & 1).astype(bool)
    assert np.array_equal(live[p][ok], np.broadcast_to(live[ix, None], p.shape)[ok])
    kept = ok & live[ix, None]
    data = {
        "names": keys[ix].copy(),
        "peers": reverse[p],
        "back": slots,
        "offered": vote[ix],
        "member": live[ix],
        "priority": np.ascontiguousarray(rows[ix, 8:14]).view("<u2"),
        "active": kept,
        "ports": ports[ix],
    }
    meta = {
        k: src[k]
        for k in (
            "manifest_sha256",
            "files_sha256",
            "receiver_offset",
            "release",
            "run",
            "seed",
        )
    }
    meta.update(radius=RADIUS, owners=len(ix), arrays=sha(data))
    return data, meta


def read():
    meta = json.loads(META.read_bytes())
    with np.load(SOURCE, allow_pickle=False) as a:
        data = dict(a)
    assert sha(data) == meta["arrays"]
    assert meta["manifest_sha256"] == survey.MANIFEST
    return data, meta


def save():
    data, meta = extract()
    out = io.BytesIO()
    np.savez_compressed(out, **data)
    SOURCE.write_bytes(out.getvalue())
    META.write_text(json.dumps(meta, indent=2) + "\n")


def parts(n, a, b):
    matrix = sparse.csr_matrix((np.ones(len(a)), (a, b)), shape=(n, n))
    return connected_components(matrix, directed=False)[1]


def board():
    data, meta = read()
    p, r, seen, on, vote = [
        data[k] for k in ("peers", "back", "member", "active", "offered")
    ]
    n = len(p)
    ok = p >= 0
    i, j = np.nonzero(ok)
    a, b = p[ok], r[ok]
    assert np.array_equal(p[a, b], i) and np.array_equal(r[a, b], j)
    live = ((vote[i] >> j) & (vote[a] >> b) & 1).astype(bool)
    assert (seen[i[live]] == seen[a[live]]).all()
    assert np.array_equal(on[i, j], live & seen[i])
    priority = data["priority"]
    assert (priority[i[live], j[live]] > 0).all()
    assert np.array_equal(priority[i[live], j[live]], priority[a[live], b[live]])
    root = np.searchsorted(data["names"], meta["receiver_offset"])
    # Reachability from 0 on the patch is sufficient, not necessary.
    local = parts(n, i[live], a[live])
    border = np.where(~ok.all(axis=1))[0]
    uncertain = np.isin(local, local[border])
    assert np.all(seen[local == local[root]])
    # Faces that could meet an unseen component reaching the boundary
    # are excluded too. Check the cyclic rule independently of positions.
    d = 3 * i + j
    other = 3 * a + b
    turn = 3 * a + (b + 1) % 3
    raw = parts(3 * n, d, turn)
    sides = d < other
    closed = sides & ~on[i, j]
    merged = parts(3 * n, np.r_[d, d[closed]], np.r_[turn, other[closed]])
    keep = sides & on[i, j]
    left, right = merged[d[keep]], merged[other[keep]]
    dims = np.bincount(merged)
    area = dims / 6
    rows = np.arange(len(left))
    inc = sparse.csr_matrix(
        (
            np.tile([1.0, -1.0], len(rows)),
            (np.repeat(rows, 2), np.stack((left, right), axis=1).ravel()),
        ),
        shape=(len(left), len(area)),
    )
    inc.eliminate_zeros()
    laps = (inc.T @ inc).tocsr()
    bad = np.zeros(n, bool)
    bad[border] = True
    bad |= uncertain & ~seen
    front = np.unique(merged.reshape(n, 3)[bad])
    connected = dijkstra(
        abs(laps), directed=False, indices=front, min_only=True, unweighted=True
    )
    counts = np.bincount(raw)
    assert np.all(counts[raw[connected[merged] > 0]] == 6)
    # Only whole merged faces, separated by more steps from every
    # uncertain boundary than a detector can read, will be used.
    faces = merged.reshape(n, 3)
    return SimpleNamespace(
        meta=meta,
        names=data["names"],
        root=root,
        faces=faces,
        data=data,
        boundary=connected,
        area=area,
        lap=laps,
        inc=inc,
        raw=raw.reshape(n, 3),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if parser.parse_args().verify:
        expected, meta = read()
        raw, observed = extract()
        assert observed == meta and sha(raw) == sha(expected)
    else:
        save()
