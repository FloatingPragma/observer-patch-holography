"""Change four halves at one home. Steer each next turn by the receiver alone."""

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from .. import run
from ..release import run as source
from . import read

ARCHIVE = Path(__file__).with_name("balance.gz")
SEED = [20261222, 234]


def prepare(rng, w, changed):
    reserves = np.full(20, 6)
    reserves[run.PARTNER[0]] += 4 * changed
    edges = [(i, j, int(rng.choice([1, -1]))) for i, j in run.MATCH]
    sim, bills = run.prepare(rng, edges, reserves, 5, w, law=run.Joint)
    transfers = [run.transfer(sim, 0, read.SITE, rng).hex() for _ in range(4 * changed)]
    run.seal(sim)
    assert np.max(abs(sim.hands[:, :4])) < 1e-12
    for i in range(20):
        end = deepcopy(sim)
        end.deposit(i)
        run.seal(end)
        assert np.array_equal(end.reserve2 - sim.reserve2, w * np.eye(20)[i])
    return sim, dict(strict=bills, transfers=transfers)


def counts(v, nanos, rng):
    angle = nanos / 10**9
    phases = run.twist(angle)
    half = run.twist(angle / 2)
    x = np.zeros((20, 5), complex)
    x[5, 3] = 1
    source.apparatus(x)
    x[:, :3] *= half
    rows = [[] for _ in range(20)]
    for n in range(read.STOPS[-1] + 1):
        if n in read.STOPS:
            y = x.copy()
            y[:, :3] *= half.conj()
            source.apparatus(y, inverse=True)
            probs = abs(y.ravel()) ** 2
            assert abs(probs.sum() - 1) < 1e-10
            probs /= probs.sum()
            shots = rng.multinomial(read.SHOTS, probs).reshape(20, 5)
            for book, row in zip(rows, shots.tolist(), strict=True):
                book.append(row)
        if n < read.STOPS[-1]:
            x = run.step(x, v, phases)
    return rows, probs


def panel(job):
    index, w = job
    rng = np.random.default_rng([*SEED, index])
    base, a = prepare(rng, w, False)
    changed, b = prepare(rng, w, True)
    books = [dict(settings=[]) for _ in range(20)]
    final = None

    def measure(nanos):
        nonlocal final
        sim = changed if nanos else base
        rows, final = counts(sim.directions(), nanos, rng)
        copies = run.publish(
            [json.dumps(r, separators=(",", ":")).encode() for r in rows]
        )
        for h, book in enumerate(books):
            book["settings"].append([nanos, json.loads(copies[h])])
        return [r[3] for r in rows[5]]

    interval = read.search(measure(0), measure)
    hit = int(rng.choice(100, p=final))
    h = hit // 5
    before = run.empty(deepcopy(changed), h, rng)
    changed.deposit(h)
    run.seal(changed)
    books[h]["offers"] = [hit, before, run.empty(changed, h, rng)]
    copies = run.publish([json.dumps(b, separators=(",", ":")).encode() for b in books])
    return dict(
        books=[json.loads(copies[h]) for h in range(20)],
        interval=interval,
        receipts=[a, b],
    )


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    jobs = list(
        enumerate(np.random.default_rng(SEED).permutation([7, 20, 32]).tolist())
    )
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(list(pool.map(panel, jobs)), separators=(",", ":")).encode()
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
