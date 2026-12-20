"""Prescribed source pair, released probes. Every arm executes full Relay."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import packet, records
from .. import law

from . import acquire

SEED = 202612207
N = 128
WAIT = 25
HERE = acquire.HERE
DATA = HERE / "remote.npz"
BOOK = HERE / "remote_receipts.json"


def cases():
    for n in range(N):
        for s in (-1, 0, 1):
            yield f"{n}-{s + 1}", n, 1 - 2 * (n % 2), s


class Opening(acquire.Opening):
    def __init__(self, n, q, s):
        super().__init__(1, n, q, s)
        self.rng = np.random.default_rng([SEED, n, 1])

    def normal(self, *, size):
        x = super().normal(size=size)
        if size == (2, 30) and 3 <= self.turn <= WAIT:
            for edges, signs, q in zip(
                acquire.EDGES, acquire.OUT, (self.q, -self.q), strict=True
            ):
                for e, r in zip(edges, signs, strict=True):
                    if (x[0, e] > x[1, e]) != (q * r > 0):
                        x[:, e] = x[::-1, e].copy()
        return x


def source(n, q, s):
    def draw(seed):
        if seed == SEED:
            return Opening(n, q, s)
        if seed == [SEED, 638]:
            return np.random.default_rng([SEED, n, 0])
        raise ValueError("unknown stream")

    return draw


def execute(job):
    base, (name, *settings) = job
    draw = source(*settings)
    a = law.settle(0, SEED, base, source=draw)
    b = law.simulate(0, SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("different legal orders")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 0)
    seals = [first]
    for home in range(1, 20):
        info, tape, hands, seal = law.deliver(*a, home)
        if (
            i != info
            or "seed" in info
            or first["active_sha256"] != seal["active_sha256"]
        ):
            raise ValueError("different active records")
        np.testing.assert_array_equal(hands, h, strict=True)
        for k, v in t.items():
            np.testing.assert_array_equal(tape[k], v, strict=True)
        seals.append(seal)
    row = dict(full=full, writes=len(h), seals=seals)
    return name, row, dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t)


def pins():
    return dict(
        seed=SEED,
        first_panel=acquire.pins(),
        files={k: packet.digest(HERE / k) for k in ("remote.py", "REMOTE_PLAN.md")},
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=5) as pool:
        for key, row, data in pool.map(execute, [(base, c) for c in cases()]):
            rows[key] = row
            arrays.update({key + "_" + name: x for name, x in data.items()})
            if len(rows) % 60 == 0 or len(rows) == 48:
                print(len(rows), flush=True)
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        c[0] for c in cases()
    ]:
        raise ValueError("different receipts")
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
                raise ValueError("bad seals")
            records.verify(i, t, h)
            yield key, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
