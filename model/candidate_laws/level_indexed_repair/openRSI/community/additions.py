"""Measure the two previously unselected V signs after direct Z."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RELEASE = run_path(str(HERE / "receiver.py"))["RELEASE"]
OPENING = run_path(str(RELEASE / "opening_run.py"))
P, REG = OPENING["P"], OPENING["REG"]


def measure(lab, i):
    a, ids, cells, _, parent, _ = P["L"]["layout"](*lab["mount"])
    c = cells[i]
    e, y = c["e0"], c["y"]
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
            b = P["release"](start, ids, cells, (0, 0, 0), sense)
            assert b.credit[ids[r]] == 0
            before = b.debit + b.credit
            for k in np.flatnonzero(before):
                assert (
                    b.words(k).tobytes().hex()
                    == lab["records"][tag + "0"][str(physical[k])]
                )
            app = P["LAB"]["Lab"](b, ids)
            for h, n in ((c["v"], 1), (y, 1)):
                app.funds(h, n + 1)
                app.command([ids[h]] * n)
            assert b.credit[ids[r]] == 1
            words = app.pages(before)
            assert sum(len(bytes.fromhex(w)) for w in words.values()) == 4
            trial = dict(
                words=words,
                front=b.front[1, :1].tolist(),
                outlet=b.words(ids[y])[:1].tobytes().hex(),
            )
            assert rows.setdefault(tag, trial) == trial
    print(lab["mount"], e, r, len(rows), flush=True)
    return dict(mount=lab["mount"], source=e, receiver=r, outlet=y, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    labs = json.loads(decompress((RELEASE.parents[1] / "books.json.gz").read_bytes()))
    data = [measure(lab, i) for lab in labs for i in (0, 1)]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "additions.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
