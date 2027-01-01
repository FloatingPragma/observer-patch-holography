"""Run both writer registrations on direct N. Follow with eight blind permissions."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OPENING = run_path(str(HERE.parent / "opening_run.py"))
P, REG = OPENING["P"], OPENING["REG"]


def measure(lab, i):
    a, ids, cells, _, parent, _ = P["L"]["layout"](*lab["mount"])
    c = cells[i]
    e, y = c["e1"], c["y"]
    r = parent[y]
    a, ids = REG(a, ids, readers=(e, r))
    quiet = P["A"]["Settlement"](a).advance()
    physical = {k: h for h, k in ids.items()}
    rows = {}
    for tag, cfg, turn in P["Q"]["programs"]():
        if turn:
            continue
        start = P["prepare"](quiet, ids, cells, cfg, turn)
        for sense in (1, -1):
            b = P["release"](start, ids, cells, (1, 1, 1), sense)
            assert b.credit[ids[r]] == 1 and b.front[1, 0] == 0
            before = b.debit + b.credit
            for k in np.flatnonzero(before):
                assert (
                    b.words(k).tobytes().hex()
                    == lab["records"][tag + "7"][str(physical[k])]
                )
            app = P["LAB"]["Lab"](b, ids)
            for h, n in ((c["g"], 3), (c["v"], 2), (y, 3)):
                app.funds(h, n + 1)
                app.command([ids[h]] * n)
            assert b.credit[ids[r]] == 2
            words = app.pages(before)
            assert sum(len(bytes.fromhex(w)) for w in words.values()) == 16
            trial = dict(
                words=words,
                front=b.front[1, :2].tolist(),
                outlet=b.words(ids[y])[:1].tobytes().hex(),
            )
            assert rows.setdefault(tag, trial) == trial
    print(lab["mount"], e, r, len(rows), flush=True)
    return dict(mount=lab["mount"], source=e, receiver=r, outlet=y, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    labs = json.loads(decompress((HERE.parents[2] / "books.json.gz").read_bytes()))
    data = [measure(lab, i) for lab in labs for i in (1, 2)]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "two.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
