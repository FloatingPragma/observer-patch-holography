"""Run every writer instruction, gate order and final detector on each mount."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "layout.py"))
Q = run_path(str(HERE / "device.py"))
A, D, LAB = L["A"], L["D"], L["T"]["LAB"]


def prepare(quiet, ids, cells, config, flip):
    plans = [D["schedule"](cfg, flip) for cfg in config]
    b = LAB["DRV"]["fork"](quiet)
    app = LAB["Lab"](b, ids)
    for c in cells:
        for k in D["SUPPLY"]:
            app.funds(c[k], 1)
    for phase in range(2):
        for c, plan in zip(cells, plans, strict=True):
            app.command([ids[c[key]] for key in plan[phase]])
    for c in cells:
        for key in D["RETIRE"]:
            app.park(c[key])
    assert b.credit.sum() == b.debit.sum() == 11 * len(cells)
    assert b.stock[-1] == 8 * len(cells) and b.stock[:-1].max() == 1
    assert not b.page.any()
    return b


def release(b, ids, cells, choices, sense):
    shot = LAB["DRV"]["fork"](b)
    app = LAB["Lab"](shot, ids)
    for c, side in zip(cells, choices, strict=True):
        app.funds(c["uv"[side]], 2)
    shot.progress[1] = 0
    assert (
        app.engine.advance(
            ctypes.byref(app.view),
            b.a.sink,
            b.a.bea,
            shot.front.shape[1],
            sense < 0,
            -1,
        )
        == 0
    )
    assert shot.settled and shot.stock[-1] == b.stock[-1]
    assert shot.debit.sum() == shot.credit.sum()
    return shot


def run(width, sense):
    a, ids, cells, chart, parent, root = L["layout"](width, sense)
    quiet = A["Settlement"](a).advance()
    assert quiet.settled and not quiet.credit.any()
    records = {}
    sites = {u: ids[int(u)] for u in chart}
    for name, config, flip in Q["programs"]():
        b = prepare(quiet, ids, cells, config, flip)
        assert not b.credit[ids[root]]
        for s in range(8):
            label, choices = str(s), Q["bits"](s)
            shot = release(b, ids, cells, choices, sense)
            assert shot.credit[ids[root]] == 3 and shot.debit[ids[root]] == 2
            assert not set(np.flatnonzero(shot.credit + shot.debit)).difference(
                sites.values()
            )
            records[name + label] = {
                u: shot.words(i).tobytes().hex() for u, i in sites.items()
            }
    print(width, sense, root, len(records), flush=True)
    return dict(
        mount=[width, sense],
        cells=cells,
        chart=chart,
        parent=parent,
        root=root,
        records=records,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    data = [run(*m) for m in A["MOUNTS"]]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
