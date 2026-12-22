"""Fresh ordinary Relay starts with unaltered offers and readouts."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import sys

from ...unison_reply import packet
from ..watch import runs as watch
from .runs import HERE, first, second

SEEDS = range(202612412, 202612508)
BOOK, DATA = HERE / "ordinary_receipts.json", HERE / "ordinary.npz"


def pins():
    return dict(
        earlier=second.pins(),
        receipt=packet.digest(second.BOOK),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "ORDINARY_PLAN.md"),
    )


def generate(repo):
    tag = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for key, row, tape in pool.map(first.execute, [(folder, k) for k in SEEDS]):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in tape.items()})
    if tag != pins():
        raise ValueError("acquisition changed")
    packet.save(BOOK, DATA, dict(**tag, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def load():
    def commitments(src):
        return [
            x["seals"][0]["active_sha256"]
            for x in json.loads(src.read_bytes())["cases"].values()
        ]

    all_seals = sum((commitments(src) for src in (first.BOOK, second.BOOK, BOOK)), [])
    if len(set(all_seals)) != 288:
        raise ValueError("duplicate")
    yield from watch.deliveries(BOOK, DATA, pins(), [(str(s),) for s in SEEDS])


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
