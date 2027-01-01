"""Expose the original writer's credit at one exterior station R."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
P = A["P"]
REG = run_path(str(HERE.parents[1] / "after/request/register.py"))["register"]


def acquire(archive, plain):
    width, sense = archive["mount"]
    a, ids, cells, chart, _, root = P["L"]["layout"](width, sense)
    r = chart[str(root)][0][0]
    e = cells[2]["e0"]
    a, ids = REG(a, ids, readers=(e, r))
    quiet = P["A"]["Settlement"](a).advance()
    physical = {i: h for h, i in ids.items()}
    grants = A["WHOLE"] if width == 4 else A["COLLAR"]
    rows = {}
    for tag, cfg, turn in P["Q"]["programs"]():
        start = P["prepare"](quiet, ids, cells, cfg, turn)
        for reverse in (False, True):
            trial = P["release"](start, ids, cells, (0, 0, 0), -1 if reverse else 1)
            assert trial.credit[a.bea] == 2
            stamp = int(trial.page[a.bea, 0])
            page = [physical[(stamp % (2**32)) - 1], stamp >> 32] if stamp else None
            shot = A["report"](trial, ids, grants, (), 2, reverse)
            frame = {
                str(physical[i]): shot.words(i).tobytes().hex()
                for i in np.flatnonzero(shot.debit + shot.credit)
            }
            assert frame == plain["books"][tag]["none"]
            front = shot.front[1, : shot.credit[a.bea]].tolist()
            out = dict(page=page, front=front)
            assert rows.setdefault(tag, out) == out
        if len(rows) % 32 == 0:
            print(width, len(rows), flush=True)
    return dict(mount=archive["mount"], source=e, receiver=r, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    labs = json.loads(decompress((HERE.parents[1] / "books.json.gz").read_bytes()))
    data = []
    for lab in labs:
        width = lab["mount"][0]
        plain = json.loads(decompress((HERE / f"books{width}.json.gz").read_bytes()))
        data.append(acquire(lab, plain))
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "passive.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
