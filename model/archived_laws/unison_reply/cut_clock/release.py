"""Execute the reserved three polarities per preparation with one new wait."""

import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from .. import law, packet, records
from . import reserve, run

BOOK = run.HERE / "release_receipts.json"
DATA = run.HERE / "release.npz"


def cases():
    seed = 2023001
    for i in range(12):
        while not reserve.eligible(seed, (4,)):
            seed += 1
        for s in (-1, 0, 1):
            yield f"{seed}-{s + 1}", seed, ("quiet", 4, s, 0, i % 4)
        seed += 1


def pins():
    return dict(
        code=reserve.pins(),
        procedure=packet.digest(Path(__file__)),
        plan=packet.digest(run.HERE / "RELEASE.md"),
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base:
        for key, seed, setting in cases():
            with patch.object(run, "SEED", seed):
                row, arr = run.execute(base, setting)
            rows[key] = dict(setting=list(setting), **row)
            arrays.update({key + "_" + k: v for k, v in arr.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    book = json.loads(BOOK.read_bytes())
    rows = book.pop("cases")
    if book != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        x[0] for x in cases()
    ]:
        raise ValueError("changed release archive")
    with np.load(DATA, allow_pickle=False) as f:
        for key, seed, setting in cases():
            row = rows[key]
            i, t, h = packet.unpack(f, key)
            if (
                row["law"] != law.LAW
                or row["setting"] != list(setting)
                or row["writes"] != len(h)
                or [s["receiver"] for s in row["seals"]] != run.HOMES
                or len({s["active_sha256"] for s in row["seals"]}) != 1
            ):
                raise ValueError("changed release delivery")
            records.verify(i, t, h)
            yield str(seed), setting, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
