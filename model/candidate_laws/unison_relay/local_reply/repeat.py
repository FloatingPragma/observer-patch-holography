"""Single independent repeat, on the previously identified order only."""

import json
from pathlib import Path
import sys

from ...unison_reply import packet
from . import runs, return_runs as original

HERE = runs.HERE
BOOK, DATA = HERE / "repeat_receipts.json", HERE / "repeat.npz"


def cases():
    for r in range(64, 192):
        for b in (0, 1):
            yield f"fixed-38-{r}-{b}", "fixed", 38, r, b


def pins():
    return dict(
        previous=original.pins(),
        driver=packet.digest(Path(__file__)),
        original=packet.digest(original.BOOK),
        plan=packet.digest(HERE / "REPEAT_PLAN.md"),
    )


def generate(repo):
    from concurrent.futures import ProcessPoolExecutor

    before = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for key, row, values in pool.map(
            original.execute, ((folder, x) for x in cases())
        ):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in values.items()})
    if before != pins():
        raise ValueError("changed inputs")
    packet.save(BOOK, DATA, dict(**before, cases=rows), arrays)
    print(
        len(json.loads(BOOK.read_bytes())["cases"]),
        sum(x["writes"] for x in rows.values()),
    )


def load():
    yield from runs.archive.deliveries(BOOK, DATA, pins(), cases())


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
