"""Independent single-arm repeats for work measurements at home 3."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
from ....unison_reply import packet
from ...watch import runs as archive
from . import fresh, runs

BOOK, DATA = runs.HERE / "work_receipts.json", runs.HERE / "work.npz"


def cases():
    for k in range(96, 160):
        yield f"{k}-0", k, 0


def pins():
    return dict(
        protocol=fresh.pins(),
        prior=packet.digest(runs.HERE / "work.json"),
        plan=packet.digest(runs.HERE / "WORK_PLAN.md"),
        driver=packet.digest(Path(__file__)),
    )


def load():
    yield from archive.deliveries(BOOK, DATA, pins(), cases())


def generate(repo):
    meta = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=4) as pool:
        jobs = [(folder, *case) for case in cases()]
        for key, row, tape in pool.map(fresh.execute, jobs):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in tape.items()})
    if pins() != meta:
        raise ValueError("inputs changed")
    packet.save(BOOK, DATA, dict(**meta, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
