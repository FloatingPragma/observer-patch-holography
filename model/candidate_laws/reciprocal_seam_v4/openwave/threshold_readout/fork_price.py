"""A static two-leaf susceptibility measurement of a single visit probability."""

import json
from math import pi
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.linalg import expm

from ... import source
from ...dynamics import Sector

EDGES = ((4, 7), (7, 6), (20, 78), (4, 0), (4, 8), (6, 20))
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def chart():
    info = source.check_chart()
    row = next(
        r
        for r in json.loads((source.RUNS / "manifest.json").read_bytes())["runs"]
        if r["level"] == 1 and r["seed"] == info["seed"]
    )
    with np.load(source.RUNS / row["archive"]) as a:
        raw = a["primary_rows"]
        ports, _ = source.native_inputs(a["neighbors"], a["reverse"], raw)
    ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    rank = {
        (i, int(j)): int(ranks[i, k]) for i, row in enumerate(ports) for k, j in row
    }
    graph = nx.Graph(sorted(rank))
    assert all(rank[j, i] == v > 0 for (i, j), v in rank.items())
    levels = [rank[e] for e in EDGES]
    assert levels == sorted(levels)
    graph.remove_edges_from(EDGES)
    graph.remove_node(4)
    paths = [
        [v, nx.shortest_path(graph, j, 3)]
        for j, v in ((7, 2), (6, 1), (20, 1), (78, -1))
    ]
    return dict(
        release=info["release"],
        manifest=info["manifest_sha256"],
        archive=info["archive_sha256"],
        priorities=levels,
        exterior=paths,
    )


def setup():
    return Sector(
        EDGES, {4: 5, 0: 1, 8: 1, 7: 1, 6: 1, 20: 1, 78: 1}, [-1, -2, -2, -1, -1, -2]
    )


def weights():
    a = np.ones(1)
    for _ in range(8):
        a = np.convolve(a, np.ones(96) / 96)
    return a[:0:-1].cumsum()[::-1]


def infer(pa, root, self_response, cross):
    ratio = pa / root
    return 4 * ratio / ((1 + ratio) ** 2 + ((self_response - cross) / pa) ** 2)


def trial(changed=False):
    s = setup()
    at = np.array([s.owners[w.index(5)] for w in s.words])
    hub, leaf, other = [np.flatnonzero(at == j)[0] for j in (4, 0, 8)]
    f = np.eye(7)
    for layer in s.layers:
        h = s._generator(layer)
        if changed:
            for e in set(layer) & {3, 4}:
                h -= pi / 16 * (np.eye(7) - np.eye(7)[s.swaps[e]])
        step = expm(-1j * h)
        if 3 in layer:
            check = abs(step[leaf, hub]) ** 2
        f = step @ f
    z, v = np.linalg.eig(f * np.exp(3j * s.electric[hub]))
    angles = (-np.angle(z) + 1) % (2 * pi) - 1
    j = np.argsort(angles)
    angles, v = angles[j], v[:, j]
    # At pulse input 0 compare -i, +i. Every column is separately normalized.
    a = np.hstack([v, v])
    a[leaf] *= np.repeat([-1j, 1j], 7)
    y = np.zeros((2, 14))
    for index, w in enumerate(weights()):
        a = f @ a
        if not index:
            first = abs(a[leaf]) ** 2
        y += w * abs(a[[leaf, other]]) ** 2
    columns = np.vstack(
        [
            angles,
            abs(v[leaf]) ** 2,
            abs(v[hub]) ** 2,
            y[:, :7],
            y[:, 7:],
            first[:7],
            first[7:],
        ]
    )
    return dict(
        direct=round(UNIT * check), lines=np.rint(columns.T * UNIT).astype(int).tolist()
    )


def unpack(row):
    angle, pa, root, x, y, z, w = np.array(row[:7]) / UNIT
    return angle, pa, root, (x - z) / 2, (y - w) / 2


def read():
    return dict(**chart(), unit=UNIT, registered=trial(), changed=trial(True))


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
