"""Relay with a hidden source edge. Only opening draws change."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np

from ...chime import sphere
from ...unison.candidate import appointments
from ...unison_reply import packet, records
from .. import law
from . import acquire, remote

SEED = 202612208
N = 256
HERE = acquire.HERE
DATA, BOOK = HERE / "bearing.npz", HERE / "bearing_receipts.json"


def addresses():
    f = sphere.sphere(0).tolist()
    log = dict(level=0, faces=f, ballots=acquire.RANK, neighbors=sphere.adjacency(f))
    _, order, ids, *_ = appointments(log)
    return [order[e] for e in np.argsort(ids)]


PAIRS = addresses()
GRID = [
    (e, s)
    for e, pair in enumerate(PAIRS)
    if set(pair).isdisjoint(acquire.SITES)
    for s in (-1, 1)
]


def cases():
    for n in range(N):
        j = int(np.random.default_rng([SEED, n, 2]).integers(len(GRID)))
        yield str(n), n, j
    for j in range(len(GRID)):
        yield f"sweep-{j}", N, j


class Opening(remote.Opening):
    def __init__(self, n, j):
        e, s = GRID[j]
        super().__init__(n, 1 - 2 * (n % 2), s)
        self.a, self.b = PAIRS[e]
        self.rng = np.random.default_rng([SEED, n, 1])

    def integers(self, top, *, size):
        if (top, size) != (7, 20):
            raise ValueError("opening")
        x = np.ones(20, int)
        x[[self.a, self.b, 4, 14]] += [-self.s, self.s, self.q, -self.q]
        return np.array([0, 1, 6])[x]

    def permutation(self, n):
        if n != 20:
            raise ValueError("ballots")
        others = [j for j in np.argsort(acquire.RANK) if j not in (self.a, self.b)]
        return np.argsort(others + [self.b, self.a])


def execute(job):
    base, (name, n, j) = job

    def draw(seed):
        if seed == SEED:
            return Opening(n, j)
        if seed == [SEED, 638]:
            return np.random.default_rng([SEED, n, 0])
        raise ValueError("stream")

    active = law.settle(0, SEED, base, source=draw)
    replay = law.simulate(0, SEED, late=True, source=draw)
    full = packet.full_digest(active)
    if active[0] != replay[0] or full != packet.full_digest(replay):
        raise ValueError("legal orders")
    law.audit(*active)
    i, t, h, first = law.deliver(*active, 0)
    seals = [first]
    for k in range(1, 20):
        info, tape, hands, seal = law.deliver(*active, k)
        if (
            i != info
            or "seed" in info
            or first["active_sha256"] != seal["active_sha256"]
        ):
            raise ValueError("disagreement")
        np.testing.assert_array_equal(hands, h, strict=True)
        for channel in t:
            np.testing.assert_array_equal(tape[channel], t[channel], strict=True)
        seals.append(seal)
    return (
        name,
        dict(full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        seed=SEED,
        previous=remote.pins(),
        files={
            k: packet.digest(HERE / k)
            for k in ("bearing_runs.py", "BEARING_PLAN.md", "chain.py")
        },
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=5) as pool:
        for key, row, data in pool.map(execute, [(base, c) for c in cases()]):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in data.items()})
            if len(rows) % 50 == 0:
                print(len(rows), flush=True)
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        c[0] for c in cases()
    ]:
        raise ValueError("receipt")
    with np.load(DATA, allow_pickle=False) as f:
        for key, row in rows.items():
            i, t, h = packet.unpack(f, key)
            seals = row["seals"]
            if (
                row["writes"] != len(h)
                or [s["receiver"] for s in seals] != list(range(20))
                or any(
                    s["active_sha256"] != seals[0]["active_sha256"]
                    or s["last_repair"] != len(h)
                    or s["last_receipt"] + 1 != s["seal"]
                    for s in seals
                )
            ):
                raise ValueError("seals")
            records.verify(i, t, h)
            yield key, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
