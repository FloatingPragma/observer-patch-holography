"""Paired settings with a new independent meter and detector stream in each trial."""

import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from .. import law, packet, records
from . import run

BOOK = run.HERE / "reserve_receipts.json"
DATA = run.HERE / "reserve.npz"


def eligible(seed, waits=(8,)):
    rng = np.random.default_rng(seed)
    rng.integers(7, size=20)
    rng.permutation(20)
    for k in range(1, max(waits) + 1):
        rng.normal(size=(2, 30))
        rng.normal(size=(12, 4))
        close = rng.normal(size=30) * np.sqrt(3)
        if k in waits and not (close[0] < -1 and close[26] > 0.5):
            return False
    return True


def cases():
    seed = 2022001
    for setting in [r for r in run.settings() if r[1] == 8] * 2:
        while not eligible(seed):
            seed += 1
        yield seed, setting
        seed += 1


def pins():
    return dict(
        reference=packet.digest(run.BOOK),
        code=run.pins(),
        procedure=packet.digest(Path(__file__)),
        plan=packet.digest(run.HERE / "RESERVE.md"),
        prediction=packet.digest(run.HERE / "clock.py"),
    )


def generate(repo):
    rows = {}
    arrays = {}
    with packet.collider(repo) as base:
        for seed, setting in cases():
            with patch.object(run, "SEED", seed):
                row, arr = run.execute(base, setting)
            rows[str(seed)] = dict(setting=list(setting), **row)
            arrays.update({str(seed) + "_" + k: v for k, v in arr.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    book = json.loads(BOOK.read_bytes())
    rows = book.pop("cases")
    if book != dict(**pins(), file=packet.digest(DATA)) or list(rows) != [
        str(k) for k, _ in cases()
    ]:
        raise ValueError("changed reserve")
    with np.load(DATA, allow_pickle=False) as f:
        for seed, setting in cases():
            key = str(seed)
            row = rows[key]
            i, t, h = packet.unpack(f, key)
            if (
                row["law"] != law.LAW
                or row["setting"] != list(setting)
                or row["writes"] != len(h)
                or [s["receiver"] for s in row["seals"]] != run.HOMES
                or len({s["active_sha256"] for s in row["seals"]}) != 1
            ):
                raise ValueError("bad deliveries")
            records.verify(i, t, h)
            yield key, setting, (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
