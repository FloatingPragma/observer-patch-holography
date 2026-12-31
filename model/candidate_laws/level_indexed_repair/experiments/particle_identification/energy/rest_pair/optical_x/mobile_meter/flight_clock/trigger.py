"""Launch both arms from a pair of delivered payments at X."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
X, GUIDE, CLOCK, ROSTER = (A[k] for k in ("X", "GUIDE", "CLOCK", "ROSTER"))


def launch(parent, mode, roster=ROSTER):
    lab = A["copy_bank"](parent, A["SPACE"] | roster)
    b = lab.b
    b.priority = b.priority.copy()
    for u in roster:
        idx = lab.ids[u]
        ordered = sorted(A["R"]["PEERS"](u), reverse=True)
        b.priority[idx] = [lab.ids[v] for v in ordered]
    lab = A["A"]["Lab"](b, lab.ids)
    if mode == "vacant":
        lab.park(X)
    if mode == "tagged":
        b.mask[lab.ids[GUIDE[2]]] = 1
        b.mask[lab.ids[CLOCK[2]]] = 2
    for v in (GUIDE[1], CLOCK[1]):
        lab.funds(v, 1)
    b.progress[1] = 0
    return lab


def collect(width, sense):
    parent, _ = A["source"](width, sense)
    trials = {}
    for i in range(64):
        lab, _ = A["commission"](parent, i)
        setup = lab.b.credit + lab.b.debit
        jobs = []
        for v in (GUIDE[1], CLOCK[1]):
            lab.face(v, X, jobs)
        row = dict(jobs=jobs, setup=lab.pages(setup))
        for mode in ("plain", "vacant", "tagged"):
            arm = launch(lab, mode)
            b = arm.b
            old = b.credit + b.debit
            sink = int(b.stock[-1])
            A["settle"](arm, width == 6)
            assert b.stock[-1] == sink
            row[mode] = arm.pages(old)
        trials[str(i)] = row
    return trials


def main():
    data = {}
    for sense in (1, -1):
        for width in (6, 7):
            row = collect(width, sense)
            assert data.setdefault(str(sense), row) == row
            print(sense, width, len(row), flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "trigger.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
