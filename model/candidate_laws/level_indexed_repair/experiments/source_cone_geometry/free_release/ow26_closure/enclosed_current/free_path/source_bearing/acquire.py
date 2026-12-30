"""Buy the registered 384-grant work rulers on each of three cleared openings."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE / "forks.py"))
RULER = run_path(str(HERE.parent / "work_range/acquire.py"))
A = RULER["A"]


def measure():
    output = {}
    offices = PREP["load"](HERE.parent.parent / "books.json.gz")
    others = PREP["load"](HERE.parent.parent / "projected/neighbours.json.gz")
    for key, arms in PREP["purchases"]().items():
        level, seed = map(int, key.split("/"))
        mesh = A["prepare"](level, seed=seed)
        stock = np.zeros_like(mesh.stock)
        stock[list(A["layers"](mesh))] = 1
        cold = A["Settlement"](
            replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
        ).advance()
        rulers, touched = {}, set()
        for arm, stations in arms.items():
            bank = cold
            if arm != "blank":
                source, q = map(int, arm.split("/"))
                bank, paid = RULER["F"]["shot"](cold, source, q)
                expected = PREP["FLIGHT"]["P"]["source_pages"](
                    offices[key], others[key], source, q
                )
                assert paid == expected
            blank = A["reserve"](bank, []).advance()
            assert np.array_equal(blank.credit, bank.credit) and np.array_equal(
                blank.debit, bank.debit
            )
            columns = {}
            for u in sorted(stations):
                book = RULER["purchase"](bank, u, PREP["BUDGET"])
                columns[str(u)] = book
                touched.update(map(int, book))
            rulers[arm] = columns
        roster = {
            str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()]
            for u in sorted(touched)
        }
        output[key] = dict(sink=int(mesh.sink), roster=roster, ruler=rulers)
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    archive = HERE / "bids.json.gz"
    raw = json.dumps(measure(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with archive.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(archive.read_bytes())
    print("The complete held purchase receipts reproduced.")
