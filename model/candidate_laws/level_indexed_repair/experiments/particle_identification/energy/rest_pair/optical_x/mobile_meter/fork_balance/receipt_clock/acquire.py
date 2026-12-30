"""Recover three dated shifts on the original optical flight with the independent pilot."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FORK = run_path(str(HERE.parent / "acquire.py"))
CLOCK = run_path(str(HERE.parents[1] / "receipt_phase/acquire.py"))
W, N, P, Z = (FORK[key] for key in ("W", "N", "P", "Z"))
T = CLOCK["T"]
PERIOD = CLOCK["PERIOD"]["branch"]
PAIRS = {"W+P": ((W, 1), (P, 1)), "2N": ((N, 2),)}
SHIFTS = {"W+P": 8, "2N": 128}


def direct_job(cut, parked):
    lab = cut.copy()
    if parked:
        lab.park(W)
    before = lab.b.credit + lab.b.debit
    i = lab.ids[W]
    step = np.array([i], dtype=np.int32)
    status = lab.engine.mounted(
        ctypes.byref(lab.view), lab.b.a.sink, lab.b.a.bea, lab.b.front.shape[1],
        step.ctypes.data, 1,
    )
    assert status in (0, 8)
    cost = int(status == 8)
    if cost:
        assert np.array_equal(before, lab.b.credit + lab.b.debit)
        lab.funds(W, 1)
        lab.command([i])
    return {"cost": cost, "ticket": lab.ticket(W), "books": lab.pages(before)}


def campaign(width, sense):
    flight, cuts = FORK["catch"](width, sense, P, True, stop_numbers=(6, 7, 8))
    assert len(cuts) == 3

    def measure(cut, buyer, history, gate=None):
        return CLOCK["survey"](cut, buyer, "branch", history, gate)

    stops = {}
    for label, station, cut in zip(("W", "N", "P"), (W, N, P), cuts, strict=True):
        stops[label] = {mode: measure(cut, station, mode)
                        for mode in ("parked", "release", "replacement")}

    final = cuts[-1]
    sources = {label: measure(final, P, ((u, 1),))
               for label, u in (("W", W), ("N", N), ("Z", Z), ("T", T))}
    pairs = {label: measure(final, P, doses) for label, doses in PAIRS.items()}
    counts = CLOCK["cycle"](stops["P"]["parked"])
    ref = counts[21:21 + PERIOD]
    assert ref == counts[21 + PERIOD:]
    bids = {}
    for first, second in (("W+P", "2N"), ("2N", "W+P")):
        index = next(i for i in range(PERIOD)
                     if ref[(i + SHIFTS[first]) % PERIOD] == 1
                     and ref[(i + SHIFTS[second]) % PERIOD] == 0)
        inquiry = index + 22
        bids[first] = {label: measure(final, P, doses, inquiry)
                       for label, doses in PAIRS.items()}
    due = {label: direct_job(cuts[0], parked)
           for label, parked in (("release", False), ("parked", True))}
    return dict(flight=flight, stops=stops, sources=sources, pairs=pairs, bids=bids, due=due)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("usage: python -IB acquire.py [--record]")
    rows = {}
    for width, sense in ((5, 1), (6, -1)):
        rows[f"{width}/{sense}"] = campaign(width, sense)
        print(width, sense, flush=True)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
