"""Run free single grants around the entire family of prepared boundaries."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
spec = run_path(str(HERE / "layout.py"))
sys.path.insert(0, str(spec["LAW"]))
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def flight(base, route, lane, mode):
    hand = np.zeros_like(base.hand)
    stock = np.zeros_like(base.stock)
    for i, home in enumerate(route):
        nxt = route[(i + 1) % len(route)]
        for k in (0, 1):
            u = 2 * home + k
            hand[u] = base.near[u].tolist().index(2 * nxt + 1 - k)
            stock[u] = 1
    source = 2 * route[0] + lane
    if mode == "stop":
        stock[2 * route[1] + 1 - lane] = 0
    if mode != "blank":
        stock[source] += 1
    opened = replace(base, stock=stock, hand=hand, mask=np.zeros_like(base.mask))
    bank = Settlement(opened).advance()
    assert bank.settled
    written = np.flatnonzero(bank.debit + bank.credit)
    return [[int(u), bank.words(u).tobytes().hex()] for u in written]


def acquire(level):
    base = prepare(level, stock=1)
    (drain,) = np.flatnonzero(~base.active[: base.sink : 2])
    survey = spec["Survey"](level, int(drain))
    panels = []
    charts = {}
    scans = [("cap", *p) for p in survey.sweep()]
    scans.extend(("pair", *p) for p in survey.pairs())
    for kind, vertices, route in scans:
        runs = {}
        if route:
            assert drain not in route
            for sense in (1, -1):
                oriented = route if sense == 1 else [route[0], *route[:0:-1]]
                for lane in (0, 1):
                    runs[f"{sense}/{lane}"] = flight(base, oriented, lane, "free")
            runs["stop"] = flight(base, route, 0, "stop")
            runs["blank"] = flight(base, route, 0, "blank")
        else:
            # Empty endpoint: the receiver at 0 has no science funding.
            quiet = Settlement(replace(base, stock=np.zeros_like(base.stock))).advance()
            assert not np.any(quiet.debit + quiet.credit)
        for books in runs.values():
            for u, _ in books:
                assert u != base.sink
                if u not in charts:
                    charts[u] = [base.near[u].tolist(), base.priority[u].tolist()]
        panels.append(
            dict(
                kind=kind,
                vertices=vertices,
                start=route[0] if route else None,
                runs=runs,
            )
        )
    return dict(level=level, drain=int(drain), charts=charts, panels=panels)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing archives.")
    for level in (1, 2):
        raw = json.dumps(acquire(level), separators=(",", ":"), sort_keys=True).encode()
        dest = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not dest.exists():
            with dest.open("xb") as handle:
                handle.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == raw
        print("Reproduced full paid survey on level", level, flush=True)
