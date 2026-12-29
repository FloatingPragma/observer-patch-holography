"""Nested physical loops based at triangle zero. Both source labels launch freely."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
base_api = run_path(str(HERE / "acquire.py"))
prepare = base_api["prepare"]
Settlement = base_api["Settlement"]
Survey = base_api["spec"]["Survey"]


def run_dual(base, route, marks, stop=False, reporter=None, launch=True):
    loads = np.zeros_like(base.stock)
    ready = np.zeros_like(base.hand)
    mask = np.zeros_like(base.mask)
    for i, h in enumerate(route):
        dest = route[(i + 1) % len(route)]
        for k in (0, 1):
            u = 2 * h + k
            loads[u] = 1
            ready[u] = base.near[u].tolist().index(2 * dest + 1 - k)
    assert route[0] == 0
    if stop:
        loads[2 * route[1] : 2 * route[1] + 2] = 0
    active_lanes = (
        (1, 1) if launch is True else (0, 0) if launch is False else tuple(launch)
    )
    if len(active_lanes) != 2 or any(k not in (0, 1) for k in active_lanes):
        raise ValueError("Specify one grant or zero at each of the two launchers.")
    loads[:2] += active_lanes
    mask[:2] = marks
    if reporter is not None:
        assert reporter != 0
        mask[2 * reporter : 2 * reporter + 2] = 4
    bank = Settlement(replace(base, stock=loads, hand=ready, mask=mask)).advance()
    assert bank.settled
    return bank


def dual(base, route, marks, stop):
    bank = run_dual(base, route, marks, stop)
    return [
        [int(v), bank.words(v).tobytes().hex()]
        for v in np.flatnonzero(bank.credit + bank.debit)
    ]


def acquire(level):
    base = prepare(level, stock=1)
    (drain,) = np.flatnonzero(~base.active[: base.sink : 2])
    survey = Survey(level, int(drain))
    rows = []
    roster = {}
    for group, route in survey.based():
        arms = {}
        if route:
            for sense in (1, -1):
                ring = route if sense == 1 else [route[0], *route[:0:-1]]
                for tag, labels, stop in (
                    ("original", (1, 2), False),
                    ("swap", (2, 1), False),
                    ("blind", (1, 1), False),
                    ("stop", (1, 2), True),
                ):
                    book = dual(base, ring, labels, stop)
                    arms[f"{sense}/{tag}"] = book
                    for u, _ in book:
                        if u not in roster:
                            roster[u] = [
                                base.near[u].tolist(),
                                base.priority[u].tolist(),
                            ]
        rows.append(dict(added=group, arms=arms))
    return dict(level=level, drain=int(drain), charts=roster, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing archives.")
    for level in (1, 2):
        raw = json.dumps(acquire(level), separators=(",", ":"), sort_keys=True).encode()
        dest = HERE / f"based{level}.json.gz"
        if sys.argv[1:] and not dest.exists():
            with dest.open("xb") as handle:
                handle.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == raw
        print("Repeated two-source based sweep at level", level, flush=True)
