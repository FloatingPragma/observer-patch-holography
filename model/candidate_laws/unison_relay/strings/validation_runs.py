"""Independent L0 panel for the signed drift test. Same unconditioned acquisition."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import packet, records
from ..echo import clock
from . import random_runs

HERE = Path(__file__).parent
BOOK, DATA = HERE / "validation_receipts.json", HERE / "validation.npz"
SEEDS = range(202612316, 202612412)


def pins():
    return dict(
        acquisition=random_runs.pins(),
        previous=packet.digest(random_runs.BOOK),
        plan=packet.digest(HERE / "DRIFT_PLAN.md"),
        driver=packet.digest(Path(__file__)),
    )


def generate(repo):
    receipt = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, arm in pool.map(
            random_runs.execute, [(folder, s) for s in SEEDS]
        ):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in arm.items()})
    if pins() != receipt:
        raise ValueError("acquisition files changed during execution")
    packet.save(BOOK, DATA, dict(**receipt, cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != list(
        map(str, SEEDS)
    ):
        raise ValueError("different receipt or inventory")
    previous = json.loads(random_runs.BOOK.read_bytes())["cases"]
    seen = {r["seals"][0]["active_sha256"] for r in previous.values()}
    with np.load(DATA, allow_pickle=False) as f:
        for key, row in rows.items():
            i, t, h = packet.unpack(f, key)
            records.verify(i, t, h)
            sig = clock.commitment(i, t, h)
            if (
                sig in seen
                or i["level"] != 0
                or row["writes"] != len(h)
                or len(row["seals"]) != 20
                or any(
                    s["receiver"] != j
                    or s["active_sha256"] != sig
                    or s["first"] != 0
                    or s["last_repair"] != len(h)
                    or s["last_receipt"] + 1 != s["seal"]
                    for j, s in enumerate(row["seals"])
                )
            ):
                raise ValueError("duplicate or unverified delivery")
            seen.add(sig)
            yield key, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
    counts = [len(h) for _, (_, _, h) in load()]
    print(
        len(counts),
        "starts,",
        counts.count(0),
        "without a write,",
        sum(counts),
        "active writes,",
        sum(v >= 2 for v in counts),
        "second writes",
    )
