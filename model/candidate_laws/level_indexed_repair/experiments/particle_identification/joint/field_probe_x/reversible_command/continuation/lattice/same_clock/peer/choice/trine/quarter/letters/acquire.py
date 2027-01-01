"""Open the three V comparison records by active reports after direct Z."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
LAB = P["LAB"]

# One forwarding opportunity at each hop. No hop tests the preparation.
SLOTS = (
    (0, True),
    (1, True),
    (2, None),
    (0, False),
    (1, False),
    (2, True),
    (0, None),
    (2, False),
)


def different(b, i):
    x, y = [int(x) // 8 for x in b.words(i) if x % 8 >= 3][:2]
    assert x in (5, 7) and y in (3, 7)
    return (x == 7) != (y == 7)


def transmit(trial, ids, paths, j, enabled, reverse, slots=SLOTS):
    b = LAB["DRV"]["fork"](trial)
    app = LAB["Lab"](b, ids)
    funds = {}
    for branch, condition in slots:
        path = paths[branch]
        if condition is not None and condition != (
            enabled and different(b, ids[path[0]])
        ):
            continue
        for hop, (u, v) in enumerate(pairwise(path)):
            i, k = ids[u], ids[v]
            if hop:
                incoming = int(b.words(i)[-1]) % 8 - 3
                assert incoming >= 0 and b.priority[i, incoming] == ids[path[hop - 1]]
            door = b.near[i].tolist().index(k)
            n = (door - int(b.hand[i])) % 3 + 1
            grant = n - int(hop > 0)
            app.funds(u, grant)
            funds[u] = funds.get(u, 0) + grant
            app.command([i] * n)
    assert 2 * (b.credit[ids[j]] - 3) == sum(2 if c is None else 1 for _, c in slots)
    before = b.words(ids[j]).tobytes()
    b.progress[1] = 0
    # The continuing deposit total includes the reports' separate grants.
    assert (
        app.engine.advance(
            ctypes.byref(app.view), b.a.sink, b.a.bea, b.front.shape[1], reverse, -1
        )
        == 0
    )
    assert b.stock.sum() == trial.stock.sum() + sum(funds.values())
    assert b.stock.min() >= 0 and b.stock[:-1].max() <= 1
    assert b.settled and b.credit.sum() == b.debit.sum()
    frame = {
        app.names[i]: b.words(i).tobytes().hex()
        for i in np.flatnonzero(b.debit + b.credit)
    }
    assert bytes.fromhex(frame[j]).startswith(before)
    return frame, funds


def run(archive):
    width, sense = archive["mount"]
    a, ids, cells, chart, parent, j = P["L"]["layout"](width, sense)
    quiet = P["A"]["Settlement"](a).advance()
    paths = []
    for cell in cells:
        path = [cell["v"], cell["y"]]
        while path[-1] != j:
            path.append(parent[path[-1]])
        paths.append(path)
    rows = {}
    common = {}
    for tag, cfg, turn in P["Q"]["programs"]():
        start = P["prepare"](quiet, ids, cells, cfg, turn)
        row = rows[tag] = {}
        for reverse in (False, True):
            trial = P["release"](start, ids, cells, (0, 0, 0), -1 if reverse else 1)
            for key, word in archive["records"][tag + "0"].items():
                assert trial.words(ids[int(key)]).tobytes().hex() == word
            for kind in ("tell", "late"):
                frame, funds = transmit(trial, ids, paths, j, kind == "tell", reverse)
                assert row.setdefault(kind, frame) == frame
                assert common.setdefault("grants", funds) == funds
                for u in frame:
                    if str(u) not in chart:
                        chart[str(u)] = [
                            [P["A"]["physical"](a, int(i)) for i in side[ids[u]]]
                            for side in (a.near, a.priority)
                        ]
        if len(rows) % 32 == 0:
            print(width, len(rows), flush=True)
    return dict(
        mount=[width, sense],
        paths=paths,
        chart=chart,
        rows=rows,
        grants=common["grants"],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    labs = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    raw = json.dumps(
        [run(lab) for lab in labs], sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
