"""Prepared open paths, closed differences. Full two-order Relay to consent."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from ...unison_reply import packet, records
from .. import law
from ..echo import clock
from ..exchange import acquire, bearing_runs as base, remote

HERE = Path(__file__).parent
BOOK, DATA = HERE / "receipts.json", HERE / "paths.npz"
SEED = 202612209
PATHS = [
    [1, 2],
    [1, 0, 6],
    [1, 2, 3, 8],
    [1, 0, 6, 16, 11],
    [1, 0, 6, 16, 11, 12],
    [1, 2, 3, 8, 17, 12],
    [1, 5, 19, 9, 2],
]


def cases():
    for route in range(7):
        for s in (-1, 1):
            yield f"cal-{route}-{s + 1}", 0, route, s
    for n in range(1, 97):
        r, sign = np.random.default_rng([SEED, n, 2]).integers(2, size=2)
        yield str(n), n, int(6 * r), int(2 * sign - 1)
    for n in range(97, 153):
        yield str(n), n, ((n - 97) // 2) % 7, 2 * ((n - 97) % 2) - 1


class Opening(remote.Opening):
    def __init__(self, n, route, s):
        super().__init__(n, 1 - 2 * (n % 2), s)
        self.rng = np.random.default_rng([SEED, n, 1])
        self.path = PATHS[route]
        self.a, self.b = self.path[0], self.path[-1]

    integers = base.Opening.integers

    def permutation(self, n):
        if n != 20:
            raise ValueError("ballots")
        leftover = [j for j in np.argsort(acquire.RANK) if j not in self.path]
        return np.argsort(leftover + self.path[::-1])

    def normal(self, *, size):
        x = super().normal(size=size)
        if size == (2, 30) and self.turn == 1:
            for e, (a, b) in enumerate(base.PAIRS):
                if self.b in (a, b):
                    # Before the path arrives, hold the sink against a single.
                    favorable = (a == self.b) == (self.s > 0)
                    if (x[0, e] > x[1, e]) != favorable:
                        x[:, e] = x[::-1, e].copy()
            for a, b in zip(self.path[:-1], self.path[1:], strict=True):
                e = base.PAIRS.index((min(a, b), max(a, b)))
                if (x[0, e] > x[1, e]) != ((a < b) == (self.s > 0)):
                    x[:, e] = x[::-1, e].copy()
        return x


def execute(job):
    root, (key, n, route, s) = job

    def draw(seed):
        if seed == SEED:
            return Opening(n, route, s)
        if seed == [SEED, 638]:
            return np.random.default_rng([SEED, n, 0])
        raise ValueError("stream")

    a = law.settle(0, SEED, root, source=draw)
    b = law.simulate(0, SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("service order")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    seals = [first]
    for j in range(1, 20):
        info, tape, hand, seal = law.deliver(*a, j)
        if info != i or "seed" in i or seal["active_sha256"] != first["active_sha256"]:
            raise ValueError("mismatch")
        for name in t:
            np.testing.assert_array_equal(t[name], tape[name], strict=True)
        np.testing.assert_array_equal(hand, h, strict=True)
        seals.append(seal)
    return (
        key,
        dict(full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        seed=SEED,
        previous=base.pins(),
        files={k: packet.digest(HERE / k) for k in ("runs.py", "PLAN.md")},
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=5) as pool:
        for name, row, arm in pool.map(execute, [(folder, c) for c in cases()]):
            rows[name] = row
            arrays.update({name + "_" + k: v for k, v in arm.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        v[0] for v in cases()
    ]:
        raise ValueError("receipt")
    with np.load(DATA, allow_pickle=False) as f:
        for name, row in rows.items():
            i, t, h = packet.unpack(f, name)
            sig = clock.commitment(i, t, h)
            if (
                row["writes"] != len(h)
                or len(row["seals"]) != 20
                or any(
                    s["receiver"] != j
                    or s["active_sha256"] != sig
                    or s["last_repair"] != len(h)
                    or s["last_receipt"] + 1 != s["seal"]
                    for j, s in enumerate(row["seals"])
                )
            ):
                raise ValueError("seals")
            records.verify(i, t, h)
            yield name, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
