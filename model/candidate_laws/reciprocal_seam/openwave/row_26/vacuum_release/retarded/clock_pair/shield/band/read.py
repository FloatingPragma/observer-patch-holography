"""All-contact readouts on the resonant connected component of the colour shield."""

from collections import defaultdict
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import kinetic as k
from .price import component

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE.parent / "readings.json").read_bytes())["fine"]
F = DATA["gap"]


def label(w):
    return {(0, 2): 0, (0, 3): 1, (1, 3): 2}[
        tuple(i for i, x in enumerate(w[:4]) if x == k.r.LOWER)
    ]


def operators(words):
    sites, edges, _ = k.inventory()
    y = np.array([k.axial(sites[w.index(k.r.RED)]) for w in words])
    index = {w: i for i, w in enumerate(words)}
    H = np.zeros((len(words), len(words)))
    tracks = defaultdict(list)
    for i, w in enumerate(words):
        for (target, write), x in k.paths(w, edges).items():
            if target in index:
                H[index[target], i] += x * (F if any(write) else 1)
            tracks[target].append((i, np.array(write), x))
    M = defaultdict(lambda: np.zeros_like(H))
    for target, paths in tracks.items():
        z = k.axial(sites[target.index(k.r.RED)])
        for (i, u, x), (j, v, b) in product(paths, repeat=2):
            factor = x * b * (2 * z - y[i] - y[j])
            if factor:
                net = tuple((edges[e], int(d)) for e, d in enumerate(u - v) if d)
                M[net][i, j] += factor
    return H, y, {key: a for key, a in M.items() if a.any()}


def embed(words, colour):
    labels = [(label(w), w.index(colour)) for w in words]
    return np.array(
        [[float(a == b) for b in sorted(set(labels))] for a in labels]
    ) / np.sqrt(5)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=1e-11, rtol=0)


def data():
    words, deps = component()
    h, y, m = operators(words)
    n = len(words)
    if n != 90 or len(deps) != 96:
        raise ValueError("Unexpected charge shell")
    close(h, h.T)
    states = np.array([label(w) for w in words])
    R, B = embed(words, k.r.RED), embed(words, k.r.BLUE)
    small = R.T @ h @ R
    close(h @ R, R @ small)
    close(h @ B, B @ small)
    es, vs = np.linalg.eigh(small)
    spectrum = np.linalg.eigvalsh(h)
    close(es[0], spectrum[0])
    G = R @ vs[:, 0]
    source = []
    movement = []
    for edge, side in [((0, 1), 2), ((2, 3), 0)]:
        block = np.outer(states == 1, states == side)
        source.append(2 * h * (block | block.T) / F)
        movement.append(sum(m[((edge, d),)] for d in (-4, 4)))
    if len(m) != 5:
        raise ValueError("Additional writes")
    mobility = -h * (y[:, None] - y[None, :]) ** 2
    if not set(abs(y[:, None] - y[None, :])[h != 0]).issubset({0, 0.5}):
        raise ValueError("Other kick harmonics")

    def read(rho):
        close(h @ rho, rho @ h)
        close(rho.trace(), 1)

        def obs(op):
            return float((rho * op.T).sum())

        t, u = map(obs, (source[0], movement[0]))
        close(t, obs(source[1]))
        close(u, -obs(movement[1]))
        close(obs(m[()]), 0)
        return dict(
            work=obs(h),
            mobility=obs(mobility),
            charges=[float(rho.diagonal()[states == j].sum()) for j in range(3)],
            source=t,
            receiver=u,
            inward_factor=t * u,
        )

    cols = []
    modes = []
    for i in (1, 9):
        v = vs[:, i]
        r = R @ v
        q = (5 * B @ v + r) / np.sqrt(24)
        close(h @ q, es[i] * q)
        for x in (r, q):
            cell = np.outer(x, x)
            modes.append(read(cell))
            cols.append(cell)
        close(modes[-1]["charges"], modes[-2]["charges"])
        close(modes[-1]["source"], modes[-2]["source"])
    a, b, c, d = cols
    first = (a + d) / 2
    da, db = (b - a) / 2, (c - d) / 2

    def proj(x):
        return np.array([(x * op.T).sum() for op in (mobility, movement[0])])

    weights = np.linalg.solve(
        np.column_stack((proj(da), proj(db))), [0, -2 * proj(first)[1]]
    )
    if not all(0 < x < 1 for x in weights):
        raise ValueError("Mixture no longer physical")
    second = first + weights[0] * da + weights[1] * db
    results = {
        name: read(cell)
        for name, cell in (
            ("ground", np.outer(G, G)),
            ("stationary_A", first),
            ("stationary_B", second),
        )
    }
    for row in results.values():
        row["inertia"] = 1 / row["mobility"]
        row["inward"] = [
            dict(
                wait=run["wait"],
                R=r["R"],
                acceleration=row["inward_factor"] * (r["far"] - r["near"]),
            )
            for run in DATA["runs"]
            if not run["impulse"]
            for r in run["rows"]
        ]
    return dict(
        F=F,
        words=n,
        departures=len(deps),
        energies=es.tolist(),
        modes=modes,
        fractions=weights.tolist(),
        results=results,
    )


if __name__ == "__main__":
    print(json.dumps(data(), indent=2))
