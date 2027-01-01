"""Four grant choices, one fixed registration and no further commands."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OPENING = run_path(str(HERE.parent / "opening_run.py"))
P = OPENING["P"]


def acquire(mount, dose):
    width, sense = mount
    station = 1096 if width == 4 else 32674312
    a, ids, cells, chart, _, j = P["L"]["layout"](width, sense)
    r = chart[str(j)][0][0]
    e = cells[2]["e0"]
    a, ids = OPENING["REG"](a, ids, readers=(e, r))
    quiet = P["A"]["Settlement"](a).advance()
    physical = {i: h for h, i in ids.items()}
    rows = {}
    for tag, cfg, turn in P["Q"]["programs"]():
        if turn:
            continue
        start = P["prepare"](quiet, ids, cells, cfg, turn)
        for q in range(4):
            # free reads just the payee under key u. Only the initial
            # disbursements vary. No change to the mesh or the preparation.
            payees = [
                {"u": c["uv"[s]]} for c, s in zip(cells, P["Q"]["bits"](q), strict=True)
            ]
            for reverse in (False, True):
                b = OPENING["free"](start, ids, payees, station, dose, reverse)
                words = {}
                for i in np.flatnonzero(b.credit + b.debit):
                    u = physical[i]
                    if str(u) not in chart:
                        chart[str(u)] = [
                            [P["A"]["physical"](a, int(d)) for d in side[i]]
                            for side in (a.near, a.priority)
                        ]
                    words[u] = b.words(i).tobytes().hex()
                front = b.front[1, : b.credit[a.bea]].tolist()
                row = dict(front=front, words=words)
                assert rows.setdefault(tag + str(q), row) == row
        if len(rows) % 64 == 0:
            print(width, len(rows), flush=True)
    return dict(
        mount=mount,
        station=station,
        dose=dose,
        source=e,
        receiver=r,
        chart=chart,
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes new archives.")
    labs = json.loads(decompress((HERE.parents[2] / "books.json.gz").read_bytes()))
    for case, dose in (
        ("choices4", 56),
        ("full4", 64),
        ("choices5", 33),
        ("choices6", 33),
    ):
        path = HERE / (case + ".json.gz")
        mount = next(lab["mount"] for lab in labs if lab["mount"][0] == int(case[-1]))
        raw = json.dumps(
            acquire(mount, dose), sort_keys=True, separators=(",", ":")
        ).encode()
        if sys.argv[1:]:
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest(), flush=True)
