"""Independent signed experiments. Local comparisons on all 5,120 homes."""

import json
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.sparse import csr_matrix
from scipy.linalg import hadamard
from ..chime import memory, ticks
from . import pulse

ROOT = Path(__file__).parent / "paired_data"
STEPS = 40
SEED = 519621
AMPLITUDE = 2**17
SITES = [(0, 0), (2, 0), (-1, 2), (1, -2), (-2, 0), (1, 2), (-1, -2)]


def opposite(log):
    k = abs(pulse.matrix(log))
    a = pulse.chart(log)
    i = a[0, 0]
    _, area, *_ = memory.chart(log)
    dist = shortest_path(
        k, directed=False, unweighted=True, indices=np.flatnonzero(area < 1)
    ).min(0)
    away = shortest_path(k, directed=False, unweighted=True, indices=i)
    j = int(np.argmax(away * (dist == dist.max())))
    return a, pulse.chart(log, root=j), int(away[j])


def produce(log, seed=SEED, launch=0):
    chart1, chart2, sep = opposite(log)
    nodes = np.array([[patch[v] for v in SITES] for patch in (chart1, chart2)])
    print(nodes, sep, flush=True)
    rng = np.random.default_rng(seed)
    edges, area, *_ = memory.chart(log)
    s, m = memory.settings(log["level"])
    h = memory.H
    # Fourteen mutually orthogonal, balanced randomly oriented sign columns.
    words = hadamard(16)[rng.permutation(16)][
        :, rng.permutation(np.arange(1, 16))[: nodes.size]
    ]
    words *= rng.choice([-1, 1], size=nodes.size)
    n = len(words)
    B = csr_matrix(
        (
            np.tile([1.0, -1.0], len(edges)) / np.sqrt(area[edges.ravel()]),
            (np.repeat(np.arange(len(edges)), 2), edges.ravel()),
        ),
        shape=(len(edges), len(area)),
    )
    D = B.T.tocsr()

    def noise(d=len(area)):
        return rng.standard_normal((d, n))

    x, p = noise() * np.sqrt(1.5), noise() * np.sqrt(1.5) + memory.impulse(log)[:, None]
    clock = ticks.Receipts(log)
    checks = []
    digest = sha256()

    def record(y):
        digest.update(y.astype("<f4").tobytes())
        checks.append(np.stack([y[0], y.mean(0), np.mean(y * y, axis=0)]))

    for _ in range(m):
        for half in range(2):
            d = B @ x
            record(d + noise(len(edges)) / np.sqrt(s))
            p += D @ (-h / 2 * d + np.sqrt(s / 4) * noise(len(edges)))
            if half == 0:
                record(p + noise() / np.sqrt(2 * s))
                x += h * p + np.sqrt(s / 2) * noise()
        clock.close()
    clock.first()
    print("full preparation recorded", digest.hexdigest(), flush=True)
    tape = []
    for t in range(STEPS + 1):
        if t:
            p -= h / 2 * (D @ (B @ x))
            x += h * p
            p -= h / 2 * (D @ (B @ x))
            clock.close()
        tape.append((x + noise() / np.sqrt(2)).T.astype("<f4"))
        p += noise() / np.sqrt(2)
        if t == launch:
            p[nodes.ravel()] += AMPLITUDE * words.T
    return dict(
        **({"launch": launch} if launch else {}),
        home_sha=log["records_sha256"],
        sites=nodes,
        signs=words,
        amplitude=AMPLITUDE,
        preparation_digest=digest.hexdigest(),
        preparation_checks=np.array(checks).astype("<f4"),
        position=np.array(tape),
        **clock.packet(),
    )


if __name__ == "__main__":
    log = json.loads((pulse.ROOT / "home.json").read_text())
    import sys

    if "--terminal" in sys.argv:
        for t in (10, 16, 22):
            item = produce(log, SEED + t, t)
            np.savez_compressed(ROOT / f"launch{t}.npz", **item)
            print(t, flush=True)
        sys.exit()
    repeat = "--repeat" in sys.argv
    raw = produce(log, SEED + int(repeat))
    np.savez_compressed(ROOT / ("repeat.npz" if repeat else "primary.npz"), **raw)
