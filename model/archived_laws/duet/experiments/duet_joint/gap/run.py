"""Rearrange two deposits at fixed total. Publish the paid projection counts."""

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from .. import run
from ...duet_cycle.memory import detector

ARCHIVE = Path(__file__).with_name("beats.gz")
STOPS = sorted(
    {2**j - k for j in range(15) for k in (0, 1)}
    | {2**j + k for j in range(10, 15) for k in (1, 2, 3)}
)
SHOTS = 32768
SITES = (1, 2, 9, 12, 13)


def opening(w, site, rng):
    reserves = np.full(20, 6)
    reserves[[0, 1]] += 16
    edges = [(a, b, -1) for a, b in run.MATCH]
    sim, bills = run.prepare(rng, edges, reserves, 5, w, law=run.Joint)
    moves = [run.transfer(sim, 1, site, rng).hex() for _ in range(16)]
    run.seal(sim)
    for h in range(20):
        end = deepcopy(sim)
        end.deposit(h)
        run.seal(end)
        assert np.array_equal(end.reserve2 - sim.reserve2, w * np.eye(20)[h])
    return sim, dict(strict=bills, offers=moves)


def launch(sim, v):
    """Split one local amplitude along contacts with the unpaid profile."""
    adj = run.layout()[0]
    tree = {5: []}
    order = [5]
    for i in order:
        for j in adj[i]:
            if j not in tree:
                tree[j] = []
                tree[i].append(j)
                order.append(j)
    weight = {}
    for i in reversed(order):
        prices, _ = sim.readiness_prices(i, sim.store_levels(i))
        p = sim.readiness_amplitudes(prices)[0][4]
        weight[i] = 1 / p + sum(weight[j] for j in tree[i])
    x = np.zeros((20, 5), complex)
    x[5, 3] = 1
    for i in order:
        left = weight[i]
        for j in tree[i]:
            s = np.sqrt(weight[j] / left)
            c = np.sqrt(1 - s * s)
            a, b = x[i, 3], x[j, 3]
            x[i, 3], x[j, 3] = c * a - s * b, s * a + c * b
            left -= weight[j]
    # The local even slot rotates to the paid direction.
    return x[:, 3, None] * v


def panel(setting):
    w, site = setting
    rng = np.random.default_rng([20261222, 230, w, site])
    sim, record = opening(w, site, rng)
    phases = run.twist(0)
    v = sim.directions()
    x = launch(sim, v)
    books = [[] for _ in range(20)]
    digests = []
    for n in range(STOPS[-1] + 1):
        if n in STOPS:
            norm = np.linalg.norm(x)
            if abs(norm - 1) > 1e-11:
                raise ValueError("Norm drift")
            prob = detector(x / norm, v)
            draws = rng.choice(40, SHOTS, p=prob).astype(np.uint8)
            counts = np.bincount(draws, minlength=40).reshape(2, 20).T
            for book, row in zip(books, counts, strict=True):
                book.append(row.tolist())
            digests.append(sha256(draws.tobytes()).hexdigest())
        if n < STOPS[-1]:
            x = run.step(x, v, phases)
    all_books = run.publish(
        [json.dumps(b, separators=(",", ":")).encode() for b in books]
    )
    return dict(
        prep=record,
        digests=digests,
        reports=[json.loads(all_books[h]) for h in range(20)],
    )


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(
            list(pool.map(panel, product((16, 32), SITES))), separators=(",", ":")
        ).encode()
    if path.exists():
        if gzip.decompress(path.read_bytes()) != out:
            raise ValueError("Different records")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(gzip.compress(out, mtime=0))
    print(len(out), sha256(out).hexdigest())


if __name__ == "__main__":
    save(int(sys.argv[1]), *map(Path, sys.argv[2:]))
