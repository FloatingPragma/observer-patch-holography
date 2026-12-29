"""Capture every paid observer book through the second possible receiver purchase."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = run_path(str(HERE / "bench.py"))
BASE = run_path(str(HERE.parent / "capture.py"))["BASE"]


def take(level):
    op = BASE["prepare"](level)
    ids = {
        2 * int(name) + lane: 2 * i + lane
        for i, name in enumerate(op.names)
        for lane in (0, 1)
    }
    public = {v: k for k, v in ids.items()}
    public[-1] = public[op.sink] = None
    station = ids[390]
    rows, charts = {}, {}
    for arm in ("SHORT", "MATCHED", "LONG"):
        hand = op.hand.copy()
        for route in (BENCH[arm], BENCH["CLOCK"], BENCH["LATE"], (390, 385)):
            for u, v in zip(route, route[1:]):
                hand[ids[u]] = list(op.near[ids[u]]).index(ids[v])
        for reverse in (0, 1):
            priority = op.priority.copy()
            if reverse:
                priority[station] = priority[station, ::-1].copy()
            for first, dose in BENCH["DOSES"]:
                h = hand.copy()
                h[ids[158]] = list(op.near[ids[158]]).index(ids[first])
                stocks = op.active.astype(np.int32)
                stocks[station] = stocks[ids[32]] = 0
                stocks[ids[158]] += dose
                bank = BASE["Settlement"](
                    replace(
                        op,
                        hand=h,
                        stock=stocks,
                        mask=np.zeros_like(op.mask),
                        priority=priority,
                    )
                )
                # One issue or receipt at a time on a station's own book. Native
                # visit boundaries remain a diagnostic, separate from the race.
                old = np.zeros_like(bank.credit)
                logs = {}
                for visit in range(1, 22):
                    bank.advance(limit=1)
                    end = bank.credit + bank.debit
                    for i in np.flatnonzero(end != old):
                        name = public[i]
                        charts[name] = [
                            [public[j] for j in slots]
                            for slots in (op.near[i], op.priority[i])
                        ]
                        logs.setdefault(name, []).append(
                            [visit, bank.words(i)[old[i] : end[i]].tobytes().hex()]
                        )
                    old = end
                assert bank.stock[-1] == 0
                rows[f"{arm}/{reverse}/{first}/{dose}"] = logs
    return dict(charts=charts, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates missing archives.")
    for level in (202, 5, 4):
        data = take(level)
        buf = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        file = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as f:
                f.write(gzip.compress(buf, mtime=0))
        assert gzip.decompress(file.read_bytes()) == buf
        print(f"Level {level}: regenerated all {len(data['rows'])} exposures.")
