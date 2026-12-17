"""Range matching of two measured contacts in observer 0's Level 202 prefix."""

import hashlib
import json
from itertools import product
from math import sqrt

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import breadth_first_order

from . import network
from .registration import HERE
from .slice import PEER, RADIUS

C = 1 / sqrt(5)
A, B = sqrt((1 - C) / 2), sqrt((1 + C) / 2)
PORTS = (3, 1, 10)
# Components parallel and perpendicular to the short contact. The sign
# is chosen so the two long contacts have a positive axial component.
FRAME = np.array([[A, B], [A, -B], [-B, 0]])
AXES = np.array([2 * (A + B), 2 * B, 2 * B])


def read():
    source = json.loads((HERE / "slice.json").read_bytes())["source"]
    with np.load(HERE / "slice.npz", allow_pickle=False) as f:
        data = dict(f)
    assert {
        k: hashlib.sha256(v.tobytes()).hexdigest() for k, v in data.items()
    } == source["patch"]["array_sha256"]
    return source, data


def tables():
    data = network.read()
    ha, cb, u, v, r = network.calibration(data["hand"], network.colour_bank())
    labels = np.array([(p, PEER[p]) for p in PORTS])
    a = np.linalg.solve(u, network.reports(ha, labels).T).T
    b = np.linalg.solve(v, network.reports(cb, labels).T).T
    np.testing.assert_allclose(a @ r, b, atol=3e-12, rtol=0)
    np.testing.assert_allclose(a @ a.T, FRAME @ FRAME.T, atol=3e-12, rtol=0)
    return a, b


def patch(data):
    names, ab, versions, ports, adj = [
        data[k] for k in ("names", "ab", "versions", "ports", "adjacent")
    ]
    p, t = ab[:, 0] + ab[:, 1], ab[:, 0] - ab[:, 1]
    h = versions % 2
    links = np.full_like(adj, -1)
    for k, port in enumerate(PORTS):
        q = np.where(h == 0, port, PEER[port])
        i, j = np.nonzero(ports == q[:, None])
        assert np.array_equal(i, np.arange(len(ports)))
        links[:, k] = adj[i, j]
        valid = links[:, k] >= 0
        end = links[valid, k]
        assert (h[valid] + h[end] == 1).all()
        assert (links[end, k] == np.flatnonzero(valid)).all()
        assert (p[end] - p[valid] == (1 - 2 * h[valid]) * (k < 2)).all()
        assert (t[end] - t[valid] == (1 - 2 * h[valid]) * (1, -1, 0)[k]).all()
    return names, p, t, h, links


def pair_graph(board, radius):
    names, p, t, h, links = board
    active = np.flatnonzero((abs(p) <= 2 * radius) & (abs(t) <= 2 * radius))
    blocks = []
    for face in (0, 1):
        for x in range(-2 * radius, 2 * radius + 1):
            ix = active[(h[active] == face) & (p[active] == x)]
            ix = ix[np.argsort(t[ix])]
            assert (np.diff(t[ix]) > 0).all()
            ii, jj = np.triu_indices(len(ix), 1)
            blocks.append(np.stack([ix[ii], ix[jj]], axis=1))
    pairs = np.concatenate(blocks)
    n = len(names)
    key = pairs[:, 0] * n + pairs[:, 1]
    order = np.argsort(key)
    sorted_key = key[order]
    assert (np.diff(sorted_key) > 0).all()
    src = np.flatnonzero(h[pairs[:, 0]] == 0)
    lengths = np.linalg.norm(tables()[0], axis=1)
    # Only the two scalar ranges decide which moves to admit.
    edges = []
    for s, r in product(range(3), repeat=2):
        if (lengths[s] > (1 + B) / 2) != (lengths[r] > (1 + B) / 2):
            continue
        i = links[pairs[src, 0], s]
        j = links[pairs[src, 1], r]
        keep = (
            (i >= 0)
            & (j >= 0)
            & (i != j)
            & (abs(p[i]) <= 2 * radius)
            & (abs(p[j]) <= 2 * radius)
            & (abs(t[i]) <= 2 * radius)
            & (abs(t[j]) <= 2 * radius)
        )
        look = i[keep].astype(np.int64) * n + j[keep]
        tgt = order[np.searchsorted(sorted_key, look)]
        assert np.array_equal(key[tgt], look)
        edges.append(np.stack([src[keep], tgt], axis=1))
    row, col = np.concatenate(edges).T
    g = csr_matrix(
        (np.ones(len(row), dtype=np.int8), (row, col)), shape=(len(pairs), len(pairs))
    )
    assert g.nnz == len(row)
    g = g + g.T
    g.sort_indices()
    return pairs, g


def point(board, pairs):
    _, p, t, h, _ = board
    left, right = pairs.T
    assert np.array_equal(p[left], p[right]) and np.array_equal(h[left], h[right])
    return np.column_stack(
        [
            (A + B) * p[left] - B * h[left],
            B * (t[right] + t[left]) / 2,
            B * (t[right] - t[left]) / 2,
        ]
    )


def index(board, pairs, x, y, z):
    _, p, t, h, _ = board
    i, j = pairs.T
    hit = np.flatnonzero(
        (h[i] == 0) & (p[i] == 2 * x) & (t[i] == 2 * (y - z)) & (t[j] == 2 * (y + z))
    )
    if len(hit) != 1:
        raise ValueError((x, y, z))
    return int(hit[0])


def survey(board, radius, paths=False):
    names = board[0]
    pairs, g = pair_graph(board, radius)
    start = index(board, pairs, 0, 0, radius // 2)
    seen, pred = breadth_first_order(g, start)
    x = point(board, pairs)
    width = np.linalg.eigvalsh(np.cov(x[seen].T, bias=True)) ** 0.5
    result = {
        "radius": radius,
        "candidates": len(pairs),
        "reachable": len(seen),
        "comparisons": g[seen].nnz // 2,
        "origin": names[pairs[start]].tolist(),
        "rms": width.tolist(),
    }
    if paths:
        journeys = []
        for axis, sign in product(range(3), (-1, 1)):
            goal = [0, 0, radius // 2]
            goal[axis] += sign * radius // 4
            end = index(board, pairs, *goal)
            trace = [end]
            while trace[-1] != start:
                prev = int(pred[trace[-1]])
                assert prev >= 0
                trace.append(prev)
            trace.reverse()
            delta = x[end] - x[start]
            journeys.append(
                {
                    "axis": axis,
                    "sign": sign,
                    "writes": len(trace) - 1,
                    "displacement": delta.tolist(),
                    "per_write": (delta / (len(trace) - 1)).tolist(),
                    "holders": names[pairs[trace]].tolist(),
                }
            )
        result["arms"] = journeys
    return result


def run():
    _, data = read()
    board = patch(data)
    return [survey(board, r, r == RADIUS) for r in (2, 4, 8, 16, 32)]


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
