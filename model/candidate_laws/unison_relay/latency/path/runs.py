"""Two full settlements from the same random start with one local input changed."""

import json
from pathlib import Path
import sys
import numpy as np

from ....unison_reply import packet
from ... import law
from ...strings import random_runs
from ...watch import runs as watch

HERE = Path(__file__).parent
BOOK, DATA = HERE / "receipts.json", HERE / "arms.npz"
SEED = 202612297


class Opening:
    def __init__(self, stream, change):
        self.rng = np.random.default_rng(stream)
        self.integers = self.rng.integers
        self.permutation = self.rng.permutation
        self.write = 0
        self.change = change

    def normal(self, *, size):
        values = self.rng.normal(size=size)
        if size == (2, 30):
            self.write += 1
            if self.write == 39 and self.change:
                values[0, 24] -= 2
        return values


def execute(folder, change):
    def source(stream):
        if stream == SEED:
            return Opening(stream, change)
        if stream == [SEED, 638]:
            return np.random.default_rng(stream)
        raise ValueError("unknown stream")

    active = law.settle(0, SEED, folder, source=source)
    late = law.simulate(0, SEED, late=True, source=source)
    full = packet.full_digest(active)
    if active[0] != late[0] or full != packet.full_digest(late):
        raise ValueError("different opposite order")
    law.audit(*active)
    info, tape, hand, first = law.deliver(*active, 0)
    if "seed" in info:
        raise ValueError("seed in record")
    seals = [first]
    for home in range(1, 20):
        i, t, h, seal = law.deliver(*active, home)
        if i != info or seal["active_sha256"] != first["active_sha256"]:
            raise ValueError("recipient disagreement")
        np.testing.assert_array_equal(h, hand, strict=True)
        for k in tape:
            np.testing.assert_array_equal(t[k], tape[k], strict=True)
        seals.append(seal)
    return dict(writes=len(hand), seals=seals, full=full), dict(
        info=np.array(json.dumps(info, sort_keys=True)), hand=hand, **tape
    )


def pins():
    return dict(
        source=random_runs.pins(),
        original=packet.digest(random_runs.BOOK),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "PLAN.md"),
    )


def generate(repo):
    tag = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder:
        for name in ("A", "B"):
            meta, tape = execute(folder, name == "B")
            rows[name] = meta
            arrays.update({name + "_" + k: v for k, v in tape.items()})
    if tag != pins():
        raise ValueError("moving inputs")
    packet.save(BOOK, DATA, dict(**tag, cases=rows), arrays)
    print({key: row["writes"] for key, row in rows.items()})


def load():
    yield from watch.deliveries(BOOK, DATA, pins(), [("A",), ("B",)])


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
