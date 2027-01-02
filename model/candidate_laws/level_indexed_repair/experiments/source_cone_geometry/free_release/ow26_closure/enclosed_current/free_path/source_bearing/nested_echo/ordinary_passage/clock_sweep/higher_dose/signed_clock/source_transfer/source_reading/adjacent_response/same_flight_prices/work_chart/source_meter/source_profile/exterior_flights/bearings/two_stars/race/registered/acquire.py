"""Collect passive readings from unchanged books in both traversals."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
PAIRS = (
    (18, 7),
    (18, 9),
    (18, 35),
    (2, 9),
    (20, 9),
    (52, 35),
    (56, 35),
    (2, 7),
    (20, 7),
    (52, 7),
    (56, 7),
)
PLAN = "76256a53fad0ed46f4098cb233831be27b72d424c5fe8a6bc3c5beeeed9c16fb"


def capture(copies, grants, rev):
    runs = A["fork"](copies, grants)
    for u in grants:
        A["release"](runs, u, rev)
    A["compare"](runs)
    ref = runs[0][1]
    assert all(b.settled and not b.remaining for _, b in runs)
    words = {
        str(int(u)): ref.words(int(u)).tobytes().hex()
        for u in np.flatnonzero(ref.credit + ref.debit)
    }
    reports = {}
    for (h, k), (idx, b) in zip(PAIRS, runs[1:], strict=True):
        for side, (u, v) in enumerate(((h, k), (k, h))):
            assert idx[u] == (0 if side == 0 else k)
            end = int(ref.credit[u])
            assert b.credit[idx[u]] == end
            values = b.front[side, :end].tolist()
            assert values == [
                event["latestForeignCredit"]
                for event in b.journal(int(idx[u]))
                if event["kind"] == "credit"
            ]
            reports[f"{u}/{v}"] = values
    return [
        sha256(
            json.dumps(words, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
        reports,
    ]


def acquire():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    arms = {False: {}, True: {}}
    peers = [A["peer_openings"](*pair) for pair in PAIRS]
    for ordinary, *twins in zip(A["S"]["sources"](), *peers, strict=True):
        mesh, rev, label, bank, _ = ordinary
        copies = [(np.arange(mesh.sink + 1), bank)]
        for idx, reverse, key, twin in twins:
            assert (reverse, key) == (rev, label)
            copies.append((idx, twin))
        A["compare"](copies)
        arms[rev][label] = capture(copies, (7, 20) * 302, rev)
        if label == A["D"]["LONG"]:
            for word in ((9, 9, 0), (20, 9, 33, 0)):
                arms[rev][str(word)] = capture(copies, word, rev)
        print(label, rev, flush=True)
    assert arms[False] == arms[True] and len(arms[False]) == 5
    return json.dumps(arms[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = acquire()
    path = HERE / "reports.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("Both traversals", sha256(raw).hexdigest())
