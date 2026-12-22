"""Certified minimum speeds for a stationary interpretation of recorded influences."""

from hashlib import sha256
import json

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from ...unison.round_screen.geometry import chart
from ..journeys import moment, survey
from . import cycle, read

HERE = read.HERE
UNIT = 1_000_000


def basis(faces):
    screen = chart(faces)
    edges = screen.edges
    xyz = screen.xyz
    h = len(xyz)
    dist = shortest_path(
        csr_matrix((np.ones(len(edges)), edges.T), shape=(h, h)),
        directed=False,
        unweighted=True,
    )
    q = dist[edges].min(axis=1)
    line = 1 + np.minimum(q[:, edges[:, 0]], q[:, edges[:, 1]]).astype(np.int16)
    np.fill_diagonal(line, 0)
    centers = []
    for group in (edges, faces):
        p = xyz[group].sum(1)
        centers.append(p / np.linalg.norm(p, axis=1, keepdims=True))
    return centers[0], centers[1], line


def home_moves(seed):
    parent, _, _ = survey.load(seed)
    t, end = np.nonzero(parent >= 0)
    start = parent[t, end]
    return start, end, t + 1


def electric(seed):
    _, data = read.load(seed)
    return data["src"], data["e"], data["t"]


def lengths(point, i, j):
    chord = np.linalg.norm(point[i] - point[j], axis=1)
    return dict(chord=chord, arc=2 * np.arcsin(np.minimum(chord / 2, 1.0)))


def certificate(n, i, j, t, cost, unit):
    cert = cycle.solve(n, i, j, cost)
    assert cycle.check(n, i, j, cost, cert)
    members = cert["cycle"]
    low = cert["total"] / (unit * len(members))
    return dict(
        **cert,
        unit=unit,
        lower=low,
        upper=low + (1 / unit if unit != 1 else 0),
        aligned_floor=int(cost.max()) / unit,
        proof=np.column_stack(
            (i[members], j[members], t[members], cost[members])
        ).tolist(),
    )


def panel(obs, points, line=None):
    src, end, time = obs
    use = src != end
    n = len(points)
    key, k = np.unique(src[use].astype(np.int64) * n + end[use], return_index=True)
    i, j = key // n, key % n
    t = time[use][k]
    results = {}
    for name, length in lengths(points, i, j).items():
        results[name] = certificate(
            n, i, j, t, np.floor(UNIT * length).astype(np.int64), UNIT
        )
    if line is not None:
        results["steps"] = certificate(n, i, j, t, line[i, j], 1)
    return dict(links=len(i), **results)


def run(faces):
    centers, homes, line = basis(faces)
    i, j = np.nonzero(line == 1)
    d = lengths(centers, i, j)
    maximum = {key: float(val.max()) for key, val in d.items()}
    results = {}
    for seed in read.SEEDS:
        U, _, _ = moment.archived(seed)
        np.testing.assert_allclose(U[:, :3], homes, atol=1e-10, rtol=0)
        results[seed] = dict(
            meters=panel(electric(seed), centers, line),
            homes=panel(home_moves(seed), homes),
        )
    return dict(
        plan=sha256((HERE / "CLOCK_PLAN.md").read_bytes()).hexdigest(),
        faces=sha256(faces.astype("<i4").tobytes()).hexdigest(),
        receipts=sha256((HERE / "receipts.json").read_bytes()).hexdigest(),
        maximum=maximum,
        histories=results,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            run(np.load(HERE / "faces.npy", allow_pickle=False)), separators=(",", ":")
        )
    )
