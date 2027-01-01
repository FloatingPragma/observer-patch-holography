"""Run one further ordinary paid job on the very copy the phase reader used."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
LAB = P["LAB"]


def bid(source, ids, outlet, sense, park, amount):
    b = LAB["DRV"]["fork"](source)
    app = LAB["Lab"](b, ids)
    start = source.debit + source.credit
    assert source.settled and b.stock[ids[outlet]] == 1
    if park:
        app.park(outlet)
    app.funds(outlet, amount)
    b.progress[1] = 0
    assert (
        app.engine.advance(
            ctypes.byref(app.view),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            sense < 0,
            -1,
        )
        == 0
    )
    assert b.settled and b.stock[-1] == source.stock[-1] + int(park)
    changes = np.flatnonzero(b.credit + b.debit - start)
    return {str(app.names[i]): b.words(i)[start[i] :].tobytes().hex() for i in changes}


def run(lab):
    width, sense = lab["mount"]
    a, ids, cells, chart, parent, root = P["L"]["layout"](width, sense)
    assert lab["chart"] == chart and lab["cells"] == cells and lab["root"] == root
    quiet = P["A"]["Settlement"](a).advance()
    outlet = 1024 if width == 4 else 32674308
    extra, trials = {}, {}
    for name, config, flip in P["Q"]["programs"]():
        if name[:2] not in ("10", "14"):
            continue
        before = P["prepare"](quiet, ids, cells, config, flip)
        for setting in range(8):
            key = name + str(setting)
            source = P["release"](before, ids, cells, P["Q"]["bits"](setting), sense)
            actual = {k: source.words(ids[int(k)]).tobytes().hex() for k in chart}
            assert actual == lab["records"][key]
            assert not set(np.flatnonzero(source.credit + source.debit)).difference(
                ids[int(k)] for k in chart
            )
            arms = [
                bid(source, ids, outlet, sense, *p)
                for p in ((False, 1), (True, 1), (True, 2))
            ]
            for k in set().union(*arms) - chart.keys():
                i = ids[int(k)]
                assert a.stock[i] == a.hand[i] == a.mask[i] == 0
                extra[k] = [
                    [P["A"]["physical"](a, int(j)) for j in edge[i]]
                    for edge in (a.near, a.priority)
                ]
            trials[key] = arms
    print(width, sense, len(trials), flush=True)
    return dict(mount=lab["mount"], extra=extra, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    books = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    data = [run(lab) for lab in books]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "bids.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
