"""Single unassisted launches on the two residents at every nested contour."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "based.py"))


def other_relay_vacant(base, path, lane):
    # Change only the co-located relay reserved for a possible second pass.
    stocks = np.zeros_like(base.stock)
    ready = np.zeros_like(base.hand)
    for i, h in enumerate(path):
        for lane_at_h in (0, 1):
            u = 2*h + lane_at_h
            v = 2*path[(i+1) % len(path)] + 1-lane_at_h
            stocks[u] = 1
            ready[u] = base.near[u].tolist().index(v)
    stocks[2*path[1]+lane] = 0
    stocks[lane] += 1
    marks = np.zeros_like(base.mask)
    marks[lane] = 1 << lane
    bank = PRIOR["Settlement"](replace(base, stock=stocks, hand=ready, mask=marks)).advance()
    assert bank.settled
    return bank


def campaign(level):
    base = PRIOR["prepare"](level, stock=1)
    drain, = np.flatnonzero(~base.active[:base.sink:2])
    survey = PRIOR["Survey"](level, int(drain))
    frames = []
    clocks = []
    charts = {}
    for _, contour in survey.based():
        if not contour:
            continue
        rows = {}
        local = {}
        for sense, path in ((1, contour), (-1, [0, *contour[:0:-1]])):
            for lane in (0, 1):
                launch = (1-lane, lane)
                marks = (1-lane, 2*lane)
                for control in ("free", "first_stop", "second_stop"):
                    if control == "second_stop" and len(path) % 2 == 0:
                        continue
                    if control == "second_stop":
                        bank = other_relay_vacant(base, path, lane)
                    else:
                        bank = PRIOR["run_dual"](base, path, marks, launch=launch,
                                                  stop=(control == "first_stop"))
                    book = {}
                    for u in map(int, np.flatnonzero(bank.credit+bank.debit)):
                        book[u] = bank.words(u).tobytes().hex()
                        if u not in charts:
                            charts[u] = [base.near[u].tolist(), base.priority[u].tolist()]
                    rows[f"{sense}/{lane}/{control}"] = book
                    if control == "free":
                        prefix = []
                        for reading in bank.journal(lane):
                            prefix.append(reading)
                            if reading["kind"] == "credit":
                                break
                        local[f"{sense}/{lane}"] = prefix
        frames.append(rows)
        clocks.append(local)
    return dict(level=level, drain=int(drain), sink=base.sink, charts=charts, arms=frames), clocks


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for level in (1, 2):
        books, clocks = campaign(level)
        for body, name in ((books, "level"), (clocks, "receivers")):
            data = json.dumps(body, sort_keys=True, separators=(",", ":")).encode()
            path = HERE / f"{name}{level}.json.gz"
            if sys.argv[1:] and not path.exists():
                path.write_bytes(gzip.compress(data, mtime=0))
            assert gzip.decompress(path.read_bytes()) == data
        print("Confirmed native books at complete level", level, flush=True)
