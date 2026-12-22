"""One source response on a regular patch of a complete sphere. No fitted chart."""

import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from ..chime import memory, ticks

ROOT = Path(__file__).parent / "pulse_data"
DIRECTIONS = np.array([(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)])


def chart(log, root=None):
    edges, a, *_ = memory.chart(log)
    adj = csr_matrix((np.ones(len(edges)), edges.T), shape=(len(a), len(a)))
    dist = shortest_path(adj, directed=False, indices=np.where(a < 1)[0]).min(0)
    root = int(dist.argmax()) if root is None else root
    # Label the annulus using only neighbours and a cyclic order at its centre.
    adj = adj + adj.T
    sets = [set(adj[i].indices.tolist()) for i in range(len(a))]
    around = [min(sets[root])]
    for i in range(5):
        around.append(min((sets[around[-1]] & sets[root]) - set(around)))
    points = {(0, 0): root, **{tuple(d): v for d, v in zip(DIRECTIONS, around)}}
    for r in range(2, int(dist[root]) + 1):
        for _ in range(2):
            for x, y in list(points):
                for dx, dy in DIRECTIONS:
                    key = (x + dx, y + dy)
                    if (
                        key in points
                        or max(abs(key[0]), abs(key[1]), abs(sum(key))) > r
                    ):
                        continue
                    near = [
                        points[p]
                        for u, v in DIRECTIONS
                        if (p := (key[0] + u, key[1] + v)) in points
                    ]
                    if len(near) < 2:
                        continue
                    options = set.intersection(*(sets[i] for i in near)) - set(
                        points.values()
                    )
                    if len(options) == 1:
                        points[key] = options.pop()
    return points


def matrix(log):
    edges, a, *_ = memory.chart(log)
    B = csr_matrix(
        (
            np.tile([1.0, -1.0], len(edges)) / np.sqrt(a[edges.ravel()]),
            (np.repeat(np.arange(len(edges)), 2), edges.ravel()),
        ),
        shape=(len(edges), len(a)),
    )
    return (B.T @ B).tocsr()


def analytic(log, src, n=48):
    K = matrix(log)
    x = np.zeros(K.shape[0])
    v = x.copy()
    v[src] = 1
    out = []
    for t in range(n + 1):
        out.append(x)
        v = v - memory.H * (K @ x)
        x = x + memory.H * v
    return np.array(out)


ROWS = (0, 2, 4, 6)
AGE = 26
PAIRS = 32
KICK = 10000
LAG = 44
SEED = 488317


def locations(log):
    p = chart(log)
    return [p[-d // 2, d] for d in ROWS]


def release(log, rng, num):
    """Integrate out preparation readouts before the first marked release.

    Iteration of independent 2x2 Gaussian channels in an orthogonal basis is
    exact for the ideal instrument. Only used in the forward acquisition.
    """
    h = memory.H
    s, m = memory.settings(log["level"])
    k, V = np.linalg.eigh(matrix(log).toarray())
    if k[1] <= 0 or abs(k[0]) > 1e-10:
        raise ArithmeticError
    k[0] = 0.0
    a = b = np.full(len(k), 1.5)
    c = np.zeros_like(k)
    x = np.zeros_like(k)
    v = memory.impulse(log) @ V
    g = -k * h / 2
    for i in range(m):
        for half in range(2):
            v += g * x
            b, c = b + 2 * g * c + g * g * a + s * k / 4, c + g * a
            if half == 0:
                x += h * v
                a, c = a + 2 * h * c + h * h * b + s / 2, c + h * b
    u, w = rng.normal(size=(2, len(k), num))
    y = x[:, None] + u * np.sqrt(a[:, None])
    z = v[:, None] + (c / np.sqrt(a))[:, None] * u + np.sqrt(b - c * c / a)[:, None] * w
    return V @ y, V @ z


def acquire(log):
    K = matrix(log)
    rng = np.random.default_rng(SEED)
    nodes = locations(log)
    jobs = np.repeat(nodes, 4 * PAIRS)
    x, p = release(log, rng, len(jobs))
    h = memory.H
    m = memory.settings(log["level"])[1]
    clock = ticks.Receipts(log)
    for _ in range(m):
        clock.close()
    clock.first()
    # Record the raw values needed for spatial averages, plus a distant control.
    keep, remote = aperture(log)
    out = np.empty((LAG + 1, len(keep), len(jobs)), np.float32)
    distant = np.empty((LAG + 1, len(jobs)), np.float32)
    for t in range(LAG + 1):
        if t:
            p -= h / 2 * (K @ x)
            x += h * p
            p -= h / 2 * (K @ x)
            clock.close()
        y = x + rng.normal(size=x.shape) / np.sqrt(2)
        out[t] = y[keep]
        distant[t] = y[remote].mean(0)
        p += rng.normal(size=p.shape) / np.sqrt(2)
        if t == 0:
            p[jobs, np.arange(len(jobs))] += KICK * np.tile(
                np.repeat([1, -1], PAIRS), len(jobs) // (PAIRS * 2)
            )
    return dict(
        pointer=out,
        reference=distant,
        seed=SEED,
        jobs=jobs,
        detectors=keep,
        distant=remote,
        amplitude=KICK,
        source_hash=log["records_sha256"],
        **clock.packet(),
    )


def aperture(log):
    d = shortest_path(
        abs(matrix(log)), directed=False, indices=locations(log), unweighted=True
    )
    # Three receivers on a regular meridian. A full sensor row for flux.
    strips = [v for (i, j), v in chart(log).items() if j in ROWS]
    keep = np.union1d(np.flatnonzero(d.min(0) <= 5), strips)
    remote = np.flatnonzero((d.min(0) > 24) & (memory.chart(log)[1] == 1))
    return keep, remote


if __name__ == "__main__":
    log = json.loads((ROOT / "home.json").read_text())
    data = acquire(log)
    np.savez_compressed(ROOT / "probe.npz", **data)
    print(len(data["distant"]), data["pointer"].shape)
