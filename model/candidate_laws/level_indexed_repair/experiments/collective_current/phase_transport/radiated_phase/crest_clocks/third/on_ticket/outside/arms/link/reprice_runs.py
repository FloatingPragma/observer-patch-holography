"""Independently reprice opening contacts on copies before and after the long run."""

import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "long_run.py"))
GUIDE, MODEL = LAB["GUIDE"], LAB["LAB"]["MODEL"]
BUYERS = (62737, 62742, 62832)


def added_residents(depth):
    if not depth:
        return set()
    seen = set(BUYERS)
    front = seen.copy()
    for _ in range(depth):
        front = {v for u in front for v in LAB["chart"](u)
                 if v not in seen and not MODEL["drain"](v//2)}
        seen.update(front)
    return seen


def survey(before, after, loc, reverse):
    names = {i: u for u, i in loc.items()}
    active = {u for u, i in loc.items() if before.a.active[i]}
    watched = set(BUYERS).union(*(LAB["chart"](u) for u in BUYERS))
    report = {}
    for phase, base in (("before", before), ("after", after)):
        measured = {}
        for u in BUYERS:
            grants = {loc[u]: 96}
            trial = GUIDE["reserve"](base, grants)
            GUIDE["advance"](trial, grants, reverse=reverse)
            assert trial.settled
            paid = 0
            cut = 0
            records = {}
            for i in np.flatnonzero(trial.debit + trial.credit > base.debit + base.credit):
                h = names[i]
                word = trial.words(i)[int(base.debit[i]+base.credit[i]):].tobytes()
                paid += sum(t % 8 < 3 for t in word)
                for k, v in enumerate(LAB["chart"](h)):
                    if v not in active and not MODEL["drain"](v//2):
                        cut += sum(t % 8 == k for t in word)
                if h in watched:
                    records[h] = word.hex()
            measured[u] = dict(paid=paid, cut=cut, books=records)
        report[phase] = measured
    return report


def run(width, target, depth):
    reference = json.loads(lzma.decompress((HERE / "long.json.xz").read_bytes()))
    raw, result = LAB["acquire"](512, width, target, residents=added_residents(depth), survey=survey)
    assert raw == reference[f"512/{target}/plain"]
    return result


def check(record, empty):
    rows = {}
    for width in ((12, 13) if empty else (2, 3)):
        for target in (1603, 189):
            for depth in ((0,) if empty else (0, 24, 30)):
                rows[f"{width}/{target}/{depth}"] = run(width, target, depth)
        print(width, "both settings and extensions", flush=True)
    file = HERE / ("empty.json.xz" if empty else "work.json.xz")
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with file.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(file.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--empty"], ["--record"], ["--empty", "--record"]):
        raise SystemExit("Enable assertions. Use [--empty] [--record] to create a missing archive.")
    check("--record" in sys.argv, "--empty" in sys.argv)
