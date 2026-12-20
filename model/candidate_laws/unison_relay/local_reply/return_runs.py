"""Fresh continuations for every local request. Each run starts from preparation."""

from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import product
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np
from ...unison_reply import packet
from . import runs

HERE = runs.HERE
SEED = 2026122103
BOOK, DATA = HERE / "return_receipts.json", HERE / "return.npz"
STARTS = (("fixed", 11), ("fixed", 38), ("random", 38))


def cases():
    for (p, n), r, b in product(STARTS, range(64), (0, 1)):
        yield f"{p}-{n}-{r}-{b}", p, n, r, b


class Fresh(runs.Inputs):
    def __init__(self, p, n, a, b, *, start, r):
        super().__init__(p, n, a, b)
        self.suffix = [SEED, start, r]
        self.detector = np.random.default_rng([runs.SEED, n, 0])

    def normal(self, *, size):
        if size == (2, 30) and self.turn == 2:
            if self.received is None:
                raise ValueError("no second commit")
            self.rng = np.random.default_rng(self.suffix + [1])
            self.detector = np.random.default_rng(self.suffix + [0])
        return super().normal(size=size)

    def random(self, count):
        return self.detector.random(count)

    def stream(self, n):
        def source(seed):
            if seed == runs.SEED or seed == [runs.SEED, 638]:
                return self
            raise ValueError("seed")

        return source


def execute(job):
    folder, (key, p, n, r, b) = job
    # Only the exogenous input provider differs. Reuse both full executions.
    with patch.object(runs, "Inputs", partial(Fresh, start=STARTS.index((p, n)), r=r)):
        return runs.execute((folder, (key, p, n, 1, b)))


def pins():
    return dict(
        previous=runs.pins(),
        receipt=packet.digest(runs.BOOK),
        seed=SEED,
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "RETURN_PLAN.md"),
    )


def generate(repo):
    before = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for key, row, values in pool.map(execute, ((folder, x) for x in cases())):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in values.items()})
            if len(rows) % 64 == 0:
                print(len(rows), flush=True)
    if before != pins():
        raise ValueError("changed inputs")
    packet.save(BOOK, DATA, dict(**before, cases=rows), arrays)
    print(len(rows), sum(x["writes"] for x in rows.values()))


def load():
    yield from runs.archive.deliveries(BOOK, DATA, pins(), cases())


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
