"""Prospective repeat of the selected-appointment free current comparison."""

from concurrent.futures import ProcessPoolExecutor
import json
from math import log
from pathlib import Path
import sys

import numpy as np

from ...unison_reply import packet, records
from . import acquire, clock, current, paths, release, score

HERE = acquire.HERE
BOOK = HERE / "repeat_receipts.json"
DATA = HERE / "repeat.npz"
INDICES = range(32, 96)


def pins():
    return dict(
        parent=packet.digest(release.BOOK),
        inputs=release.pins(),
        files={
            s: packet.digest(HERE / s)
            for s in ("repeat.py", "paths.py", "current.py", "CURRENT_PLAN.md")
        },
    )


def generate(repo):
    rows, arrays = {}, {}
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=4) as pool:
        for i, (row, data) in zip(
            INDICES,
            pool.map(release.execute, [base] * len(INDICES), INDICES),
            strict=True,
        ):
            rows[str(i)] = row
            arrays.update({str(i) + "_" + name: x for name, x in data.items()})
    packet.save(BOOK, DATA, dict(**pins(), cases=rows), arrays)


def load():
    meta = json.loads(BOOK.read_bytes())
    rows = meta.pop("cases")
    if meta != dict(**pins(), file=packet.digest(DATA)) or list(rows) != list(
        map(str, INDICES)
    ):
        raise ValueError("wrong panel")
    with np.load(DATA, allow_pickle=False) as f:
        for key, row in rows.items():
            i, t, h = packet.unpack(f, key)
            seals = row["seals"]
            if (
                row["writes"] != len(h)
                or [s["receiver"] for s in seals] != list(range(20))
                or any(
                    s["active_sha256"] != seals[0]["active_sha256"]
                    or s["last_repair"] != len(h)
                    or s["last_receipt"] + 1 != s["seal"]
                    for s in seals
                )
            ):
                raise ValueError("bad receiver")
            records.verify(i, t, h)
            if clock.commitment(i, t, h) != seals[0]["active_sha256"]:
                raise ValueError("bad history")
            yield key, (i, t, h)


def report():
    base = next(acquire.load())[1]
    info = value = 0.0
    rows = []
    for _, (i, t, h) in load():
        row = paths.ancestry(i, t["lab"], 4)
        if row != paths.ancestry(i, t["lab"], 4, reverse=True):
            raise ValueError("ambiguous route ordering")
        inc, v = current.meter(i, t, row["motions"])
        info += inc
        value += v
        rows.append(row)
        score.verify_prefix((i, t, h), base, 0)
        if row["source"] != (13 if h[2, 5] == 1 else 1):
            raise ValueError("different initial transfer")
    scores = {
        str(a): float((1 - a) * value - (1 - a * a) * info / 2) for a in (0, 1.8, -1)
    }
    return dict(
        receipt=packet.digest(BOOK),
        steps=sum(len(row["motions"]) for row in rows),
        signed_score=value,
        information=info,
        gain=value / info,
        log_unit_vs=scores,
        both_above_cut=min(scores["0"], scores["1.8"]) > log(100),
        **paths.counts(rows),
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        generate(Path(sys.argv[1]))
    print(json.dumps(report(), indent=1, allow_nan=False))
