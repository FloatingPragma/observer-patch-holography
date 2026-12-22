"""Inspect the only home-0 display after route selection, including earlier local sightings."""

import json
from pathlib import Path
import sys
import numpy as np
from .. import law, run
from . import packet, read

KEY = "L3-1573002"


def trace(words, peers, row):
    homes = (row["a"], row["m"], row["b"])
    return [
        dict(
            t=t,
            reports=[
                dict(
                    home=i,
                    partners=peers[t - 1, i].tolist(),
                    codes=words[t - 1, i].tolist(),
                )
                for i in homes
            ],
        )
        for t in range(row["t"], row["u"] + 1)
    ]


def verify(root):
    meta = packet.pins()
    folder = root / KEY
    case = packet.archive.cases()[KEY]
    if packet.archive.digest(root / "manifest.json") != meta["manifest"] or case[
        "files"
    ] != {f: packet.archive.digest(folder / f) for f in run.booking.FILES}:
        raise ValueError("wrong settlement")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as a, np.load(folder / "versions.npz") as b:
        tape, book = dict(a), dict(b)
    law.audit(log, tape, book)
    only = {k: [r for r in read.starts(k)[0] if r["a"] == 0] for k in packet.keys()}
    [(k, row)] = [(k, r) for k, rows in only.items() for r in rows if "u" in r]
    if k != KEY or row["result"] != "displayed":
        raise ValueError("wrong display")
    head = packet.archive.inputs(k)[0]
    recorded = trace(*packet.read(k)[:2], row)
    receipts = []
    for who in (0, row["m"], row["b"], 1279):
        info, measures, _, seal = law.deliver(log, tape, book, who)
        if (
            "seed" in info
            or who != seal["receiver"]
            or seal["active_sha256"] != case["seals"][0]["active_sha256"]
            or (who in (0, 1279) and seal not in case["seals"])
        ):
            raise ValueError("wrong receipt")
        payload = packet.extract(head, info, measures)
        if trace(payload["words"], payload["peers"], row) != recorded:
            raise ValueError("different readings")
        receipts.append(seal)
    return dict(
        manifest=meta["manifest"],
        key=k,
        seals=receipts,
        all_zero_attempts=only,
        trace=recorded,
    )


if __name__ == "__main__":
    print(json.dumps(verify(Path(sys.argv[1])), indent=1))
