"""Give all grants for the two readings before the free release."""

import ctypes
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "passive.py"))
P, REG = F["P"], F["REG"]
DRV = P["LAB"]["DRV"]


def free(start, ids, cells, station, dose, reverse):
    from engine import totals

    b = DRV["fork"](start)
    engine = DRV["native"]()
    view = DRV["View"](*(getattr(b, f).ctypes.data for f in DRV["FIELDS"]))
    commands = [-1 - ids[station], dose]
    assert b.stock[ids[station]] == 0
    for c in cells:
        commands.extend((-1 - ids[c["u"]], 2))
    script = np.asarray(commands, dtype=np.int32)
    assert (
        engine.mounted(
            ctypes.byref(view),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            script.ctypes.data,
            len(script),
        )
        == 0
    )
    # Reserve enough local book space for this larger release. The independent
    # order gives only counts. Keep every writer entry and clock mark intact.
    stock, hand, sent = totals(replace(b.a, stock=b.stock, hand=b.hand))
    incoming = np.zeros_like(b.credit)
    np.add.at(incoming, b.near.ravel(), sent.ravel())
    used = b.credit + b.debit
    b.start = np.r_[np.int64(0), np.cumsum(used + incoming + sent.sum(axis=1))]
    b.tape = np.zeros(int(b.start[-1]), dtype=np.uint8)
    for i in np.flatnonzero(used):
        b.tape[b.start[i] : b.start[i] + used[i]] = start.words(i)
    b.front = np.pad(start.front, ((0, 0), (0, int(incoming.max()))))
    view = DRV["View"](*(getattr(b, f).ctypes.data for f in DRV["FIELDS"]))
    b.progress[1] = 0
    assert b.progress[0] % 2 == 0
    assert (
        engine.advance(
            ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], reverse, -1
        )
        == 0
    )
    assert b.settled and b.stock.sum() == start.stock.sum() + 6 + dose
    assert (
        b.stock[:-1].max() == 1
        and b.stock.min() >= 0
        and b.credit.sum() == b.debit.sum()
    )
    for a, t in ((b.stock, stock), (b.hand, hand), (b.sent - start.sent, sent)):
        assert np.array_equal(a, t)
    return b


def acquire(archive):
    width, sense = archive["mount"]
    station, total = (1096, 51) if width == 4 else (32674312, 33)
    a, ids, cells, chart, _, root = P["L"]["layout"](width, sense)
    r = chart[str(root)][0][0]
    e = cells[2]["e0"]
    a, ids = REG(a, ids, readers=(e, r))
    quiet = P["A"]["Settlement"](a).advance()
    physical = {i: h for h, i in ids.items()}
    rows = {}
    for tag, cfg, turn in P["Q"]["programs"]():
        start = P["prepare"](quiet, ids, cells, cfg, turn)
        row = rows[tag] = {}
        for reverse in (False, True):
            for dose in (total, total - 1):
                b = free(start, ids, cells, station, dose, reverse)
                words = {}
                for i in np.flatnonzero(b.credit + b.debit):
                    u = physical[i]
                    if str(u) not in chart:
                        chart[str(u)] = [
                            [P["A"]["physical"](a, int(d)) for d in side[i]]
                            for side in (a.near, a.priority)
                        ]
                    words[u] = b.words(i).tobytes().hex()
                stamp = int(b.page[a.bea, 0])
                page = [physical[(stamp % (2**32)) - 1], stamp >> 32] if stamp else None
                front = b.front[1, : b.credit[a.bea]].tolist()
                out = dict(page=page, front=front, words=words)
                assert row.setdefault(dose, out) == out
        if len(rows) % 32 == 0:
            print(width, len(rows), flush=True)
    return dict(
        mount=archive["mount"],
        source=e,
        receiver=r,
        station=station,
        chart=chart,
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes new archives.")
    labs = json.loads(decompress((HERE.parents[1] / "books.json.gz").read_bytes()))
    for lab in labs:
        width = lab["mount"][0]
        raw = json.dumps(acquire(lab), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"opening{width}.json.gz"
        if sys.argv[1:]:
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest(), flush=True)
