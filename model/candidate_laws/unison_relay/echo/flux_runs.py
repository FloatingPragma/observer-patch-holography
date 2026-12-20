"""Fresh detector and stationary-meter trials on the extended appointment."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import packet, records
from .. import fresh, law
from . import extend

HERE = extend.HERE
BOOK = HERE / "flux_receipts.json"
DATA = HERE / "flux.npz"
COUNT = 32


class Trial(extend.Hold):
    def __init__(self, stream, index):
        super().__init__(stream, 0, "native", index)
        self.continuation = np.random.default_rng([202612205, index, stream])

    def normal(self, *, size):
        if self.n == 4 and size == (2, 30):
            self.fresh = self.continuation
        return super().normal(size=size)

    def random(self, size):
        if self.n == 4:
            self.fresh = self.continuation
        x = super().random(size)
        if self.n == 3:
            x[1] = np.random.default_rng([202612205, self.trial, 2]).random()
        return x


def execute(job):
    base, index = job

    def draw(seed):
        if seed == fresh.SEED:
            return Trial(1, index)
        if seed == [fresh.SEED, 638]:
            return Trial(0, index)
        raise ValueError("unknown stream")

    a = law.settle(0, fresh.SEED, base, source=draw)
    b = law.simulate(0, fresh.SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("service order")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 13)
    if len(h) <= extend.LAST or "seed" in i:
        raise ValueError("incomplete hold")
    seals = [first]
    for site in range(20):
        if site == 13:
            continue
        info, tape, hand, last = law.deliver(*a, site)
        if i != info or last["active_sha256"] != first["active_sha256"]:
            raise ValueError("different histories")
        np.testing.assert_array_equal(hand, h, strict=True)
        for name, value in t.items():
            np.testing.assert_array_equal(tape[name], value, strict=True)
        seals.append(last)
    seals.sort(key=lambda s: s["receiver"])
    return (
        str(index),
        dict(full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        parent=packet.digest(extend.BOOK),
        inputs=extend.pins(),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "FLUX_PLAN.md"),
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, data in pool.map(
            execute, [(base, index) for index in range(COUNT)]
        ):
            print(key, row["writes"], flush=True)
            rows[key] = row
            arrays.update({key + "_" + name: x for name, x in data.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != list(
        map(str, range(COUNT))
    ):
        raise ValueError("panel mismatch")
    with np.load(DATA, allow_pickle=False) as f:
        for key, row in rows.items():
            i, t, h = packet.unpack(f, key)
            seals = row["seals"]
            if (
                row["writes"] != len(h)
                or [s["receiver"] for s in seals] != list(range(20))
                or any(
                    s["last_repair"] != len(h) or s["last_receipt"] + 1 != s["seal"]
                    for s in seals
                )
                or len({s["active_sha256"] for s in seals}) != 1
            ):
                raise ValueError("incomplete comparison")
            records.verify(i, t, h)
            yield key, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
