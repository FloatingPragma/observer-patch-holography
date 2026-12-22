"""Stress test the optical placements against every archived L1 visit list."""

import gzip
import json
from pathlib import Path
import numpy as np

from ....unison_reply import packet
from ..windows import acquire, paths, schedule
from . import collect, fresh, radial

OUT = Path(__file__).with_suffix(".json")
GROUPS = ("opening", "late", "addressed", "paths", "crossed", "held", "fresh", "pair")


def raw(name):
    if name == "pair":
        book, tape = collect.BOOK, collect.DATA
    elif name == "fresh":
        book, tape = fresh.paths(name)
    else:
        book, tape = acquire.paths(name)
    header = json.loads(gzip.decompress(book.read_bytes()))
    if header["file"] != packet.digest(tape):
        raise ValueError("wrong tape")
    cases = header["cases"]
    labels = []
    if isinstance(cases, list):
        cases = {str(j): r for j, r in enumerate(cases)}
    for key, row in cases.items():
        labels.extend((key, j + 1) for j in range(row["info"]["passes"]))
    with np.load(tape, allow_pickle=False) as saved:
        if len(labels) != len(saved["lab"]):
            raise ValueError("wrong length")
        return packet.digest(book), labels, saved["lab"]


def report():
    info = paths.controls()[202612914][0]
    slot, models = radial.frames(info)
    store = {}
    summary = {}
    for name in GROUPS:
        receipt, labels, visits = raw(name)
        rows = []
        for (arm, w), q in zip(labels, visits, strict=True):
            identity = q.tobytes()
            if identity not in store:
                store[identity] = {}
                for k in ("moving", "patch"):
                    z = schedule.solve(models[k]["cost"], slot, q)
                    store[identity][k] = {
                        j: z[j] for j in ("start", "contacts", "finish", "budget")
                    }
            rows.append(dict(arm=arm, write=w, **store[identity]))

        def maxcost(k):
            return max(r[k]["budget"] for r in rows)

        def failures(k):
            return [row for row in rows if row[k]["budget"] + models[k]["free"] > 1]

        summary[name] = dict(
            receipt=receipt,
            writes=len(rows),
            flat_relay=maxcost("moving"),
            patch_relay=maxcost("patch"),
            flat_misses=failures("moving"),
            patch_misses=failures("patch"),
        )
    # Fitting the duration of the accelerated segment is a retrospective control.
    cost = max(r["flat_relay"] for r in summary.values())
    free = 0.125
    amplitude = np.sqrt(1 - free**2) / (2 * radial.CYCLES)
    if amplitude >= 0.002 * radial.R:
        raise ValueError("scale")
    return dict(
        groups=summary,
        unique_orders=len(store),
        total=sum(s["writes"] for s in summary.values()),
        maximum_flat_free=1 - cost,
        retuned_free=free,
        retuned_worst=free + cost,
        retuned_excursion=amplitude / radial.R,
    )


if __name__ == "__main__":
    data = report()
    print({k: v for k, v in data.items() if k != "groups"})
    print(
        [
            (n, v["writes"], len(v["flat_misses"]), len(v["patch_misses"]))
            for n, v in data["groups"].items()
        ]
    )
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
