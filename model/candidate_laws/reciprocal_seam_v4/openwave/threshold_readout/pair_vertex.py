"""Two opposite signed marks in the same twelve-holder momentum aperture."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from ..row_13.joint_rates import replay
from . import mixed_scale as m

UNIT = 10**10
APERTURES = {"full": list(range(6)), "idle": [0, 2, 4], "live": [1, 3, 5]}


def setup(mounted=False):
    raw = Path(m.__file__).with_suffix(".json").read_bytes()
    chart, graph = m.wiring(mounted)
    assert chart == json.loads(raw)["chart"]
    holders = m.GUIDE
    held = [(15, holders[0]), (22, holders[-1])]
    assert all(graph.has_edge(i, j) and i not in holders for i, j in held)
    labels = dict.fromkeys(holders, 0)
    labels[14], labels[32] = 1, 5
    order = np.argsort(chart["priorities"], kind="stable")
    s = m.Sector(
        [m.EDGES[k] for k in order], labels, [2 if k == 0 else -1 for k in order]
    )
    assert sorted(order[list(s.layers[0])]) == [2, 6, 10]
    assert s.exterior == tuple(-int(j in (14, 76)) for j in s.owners)
    x, y = np.array(
        [[holders.index(s.owners[w.index(c)]) for w in s.words] for c in (1, 5)]
    )
    ids = np.full((12, 12), -1)
    ids[x, y] = np.arange(len(x))
    assert np.sum(ids >= 0) == 132
    return (
        s,
        ids,
        abs(x - y),
        dict(
            release=chart["release"],
            manifest_sha256=chart["manifest_sha256"],
            source_sha256=sha256(raw).hexdigest(),
            holders=list(holders),
            priorities=chart["priorities"],
            held_positive_to=[list(row) for row in held],
            unit=UNIT,
            cells=APERTURES,
        ),
    )


def record(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


def modes(n):
    i, j = np.indices((n, n))
    k = np.arange(1, n // 2 + 1) * 2 * np.pi / n
    return np.exp(1j * k[:, None, None] * (i - j)) / n


def experiment(s, ids, distance, extra):
    # Include the two fixed outside unit writes in both arms.
    h = s._generator(s.layers[0]) + np.diag(2 / 108 + extra * (distance == 1))
    u = expm(-1j * h)
    train = record(
        [
            abs(u[ids[3, 2], ids[2, 3]]) ** 2,
            abs(u[ids[3, 9], ids[2, 9]]) ** 2,
            abs(u[ids[2, 9], ids[2, 9]] - u[ids[3, 9], ids[2, 9]]) ** 2 / 2,
        ]
    )
    grid = ids[::2, 1::2]
    ref = grid[0, 0]
    signs = []
    for i in grid.ravel()[1:]:
        row = []
        for z in (1, -1j):
            v = (u[:, ref] + z * u[:, i]) / np.sqrt(2)
            row.extend(abs(v[ref] + t * v[i]) ** 2 / 2 for t in (1, -1))
        signs.append(row)
    runs = {}
    for name, cells in APERTURES.items():
        n = len(cells)
        chosen = grid[np.ix_(cells, cells)]
        x = np.zeros(len(u))
        x[chosen] = 1 / n
        out = (u @ x)[chosen]
        ports = np.sum(modes(n).conj() * out, axis=(1, 2))
        runs[name] = record([*abs(ports) ** 2, 1 - np.linalg.norm(out) ** 2])
    return dict(local=train, signs=record(signs), transfer_and_miss=runs)


def read(mounted=False):
    s, ids, distance, meta = setup(mounted)
    return dict(
        **meta,
        registered=experiment(s, ids, distance, 0),
        adjacent=experiment(s, ids, distance, 0.1),
    )


def angles(signs):
    a, b, c, d = np.array(signs).T / UNIT
    z = (a - b) + 1j * (c - d)
    assert np.min(abs(z)) > 0.49
    return np.r_[0, -np.angle(z)].reshape(6, 6)


def estimate(local):
    swap, p, odd = np.asarray(local) / UNIT
    g = np.arcsin(np.sqrt(swap))
    return g, g * (2 * odd - 1) / p


def kernels(n):
    k = np.arange(1, n // 2 + 1) * 2 * np.pi / n
    return (12 / n / np.sin(k / 2) ** 2 - 1) / n


def scores(matrix, cells):
    return np.sum(
        modes(len(cells)).real * matrix[np.ix_(cells, cells)], axis=(1, 2)
    ) / len(cells)


def forecast(g, tau):
    i, j = np.indices((6, 6))
    moves = np.where(i == j, i % 2, i % 2 + j % 2)
    d = np.sign(i - j) * tau / 2
    w = np.hypot(g, d)
    stay = np.exp(-1j * (g + d)) * (np.cos(w) + 1j * d * np.sin(w) / w)
    return np.exp(-1j * tau * abs(2 * (i - j) - 1)) * stay**moves


verify = replay("registered", "adjacent")

if __name__ == "__main__":
    cli(read, __file__, verify=verify)
