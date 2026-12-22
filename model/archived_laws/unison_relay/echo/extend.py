"""Test the echo together with two long chains of actual previous-version imports."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import packet, records
from .. import fresh, law
from . import acquire

HERE = acquire.HERE
BOOK = HERE / "clock_receipts.json"
DATA = HERE / "clock.npz"
LAST = 64
# From the delivered neighbor table. 11 takes the higher offer and
# 1, 13 and 19 the lower. These twelve edges are disjoint as addresses.
LOW_WINS = (1, 7, 8, 9, 10, 15, 28)
HIGH_WINS = (0, 5, 14, 16, 24)


class Hold(acquire.Source):
    def normal(self, *, size):
        x = super().normal(size=size)
        if size == (2, 30) and 4 <= self.n <= LAST:
            groups = (
                (((15,), True),)
                if self.n == 4
                else ((LOW_WINS, True), (HIGH_WINS, False))
            )
            for edges, lower in groups:
                for e in edges:
                    if (x[0, e] > x[1, e]) != lower:
                        x[:, e] = x[::-1, e].copy()
        return x


def cases():
    return [v for v in acquire.cases() if v[2] in ("native", "fivePlus", "fiveMinus")]


def execute(job):
    base, (key, pulse, mode, n) = job

    def draw(seed):
        if seed == fresh.SEED:
            return Hold(1, pulse, mode, n)
        if seed == [fresh.SEED, 638]:
            return Hold(0, pulse, mode, n)
        raise ValueError("unexpected input stream")

    a = law.settle(0, fresh.SEED, base, source=draw)
    b = law.simulate(0, fresh.SEED, late=True, source=draw)
    full = packet.full_digest(a)
    if a[0] != b[0] or full != packet.full_digest(b):
        raise ValueError("different settlement")
    law.audit(*a)
    i, t, h, first = law.deliver(*a, 13)
    if len(h) <= LAST or "seed" in i:
        raise ValueError("failed to extend")
    seals = [first]
    for site in range(20):
        if site == 13:
            continue
        info, tape, hand, last = law.deliver(*a, site)
        if info != i or first["active_sha256"] != last["active_sha256"]:
            raise ValueError("mismatched history")
        np.testing.assert_array_equal(hand, h, strict=True)
        for name, value in t.items():
            np.testing.assert_array_equal(tape[name], value, strict=True)
        seals.append(last)
    seals.sort(key=lambda r: r["receiver"])
    return (
        key,
        dict(full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def pins():
    return dict(
        parent=packet.digest(acquire.BOOK),
        inputs=acquire.pins(),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "CLOCK_PLAN.md"),
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=3) as pool:
        for key, row, data in pool.map(execute, [(base, c) for c in cases()]):
            print(key, row["writes"], flush=True)
            rows[key] = row
            arrays.update({key + "_" + name: x for name, x in data.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        c[0] for c in cases()
    ]:
        raise ValueError("input mismatch")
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
