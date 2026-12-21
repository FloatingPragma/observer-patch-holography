"""Only the two launch addresses and the reunion receipt enter each bearing."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

from . import echo, face_read, flight, outside, rim_trial

OUTER = {
    "ring": "a9c7f37838e0915b6012ebd351295a3eb27f31d0a81bc8736e5494337e821fa3",
    "face": "03f36d6c96253ba001292847a07c9adadd042692d92fef09064a5178579021e8",
}


def cases(folder):
    digest = sha256((folder / "manifest.json").read_bytes()).hexdigest()
    if folder.name in OUTER:
        if digest != OUTER[folder.name]:
            raise ValueError("Wrong adjacent releases")
        return face_read.runs(folder)
    obj = json.loads((folder / "manifest.json").read_bytes())
    inputs = json.loads((folder / "inputs.json").read_bytes())
    runs = obj.pop("runs")
    assert obj == inputs
    assert [(r["law"], r["arm"], r["separation"], r["seed"]) for r in runs] == list(
        rim_trial.designs()
    )
    return runs


def launch(record):
    prep = record["preparation"]
    assert prep["attempts"][-1][0] == "strict"
    live = set(prep["edge"])
    for row in record.get("booked", []):
        kind, _, _, homes, _, _, before, after, _ = row
        assert kind == "reserve"
        if before == after:
            continue
        assert sorted(before) == [6, 7] and before == after[::-1]
        a, b = homes if before[0] == 7 else homes[::-1]
        assert a in live and b not in live
        live.remove(a)
        live.add(b)
    assert len(live) == 2
    return tuple(sorted(live))


def receiver(reports):
    """Report order does not matter. One closing transfer has two participants."""
    copies = {}
    for kind, homes, before, after in reports:
        if kind != "reserve" or 8 not in after:
            continue
        assert len(set(homes)) == 2 and before == [7, 7] and sorted(after) == [6, 8]
        who = homes[after.index(8)]
        for h in homes:
            if h in copies:
                raise ValueError("Duplicate receipt")
            copies[h] = who
    if len(copies) != 2:
        raise ValueError("Missing or repeated reunion")
    # Supplied publication on the contacts confirmed by the pulse.
    # Flood only the receiver label, with no simulation timestamp.
    graph = outside.contacts()
    for _ in range(19):
        extra = {v: t for h, t in copies.items() for v in graph[h]}
        copies.update(extra)
        if len(copies) == 20:
            break
    assert len(copies) == 20 and len(set(copies.values())) == 1
    return copies[13]


def ticks(reports):
    """Local answers on designated questions while holding a half."""
    homes = [[0, 0] for _ in range(20)]
    for kind, choice, who, answers, prices in reports:
        if kind in ("face", "load") and prices[choice] == 7 and answers[choice]:
            homes[who[choice]][int(kind == "face")] += 1
    return [sum(col) for col in zip(*homes, strict=True)]


def extract(job):
    folder, record = job
    rows = echo.packet(folder, record)
    target = receiver((r[0], r[3], r[6], r[7]) for r in rows)
    clocks = ticks((r[0], r[2], r[3], r[4], r[6]) for r in rows)
    return [record["law"], launch(record), target, clocks]


def read(base, folders, outfile, workers):
    result = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for folder in folders:
            data = list(
                pool.map(extract, ((folder, r) for r in cases(folder)), chunksize=12)
            )
            result[folder.name] = dict(
                manifest=sha256((folder / "manifest.json").read_bytes()).hexdigest(),
                records=data,
            )
            print(folder.name, len(data), flush=True)
    with (base / outfile).open("xb") as f:
        f.write(flight.encode(result))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("--adjacent", type=Path)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    if args.adjacent:
        read(args.base, [args.adjacent / k for k in OUTER], "outer.json", args.workers)
    else:
        read(args.base, [args.base / "deeper"], "deeper.json", args.workers)
