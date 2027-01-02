"""Opening B. Compare ordinary and peer-registered copies in both orders."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
OUT = HERE / "books.json.gz"


def acquire():
    result = {}
    for ordinary, peer in zip(
        A["S"]["sources"](), A["peer_openings"](18, 7), strict=True
    ):
        mesh, rev, label, bank, _ = ordinary
        idx, reverse, key, twin = peer
        assert (reverse, key) == (rev, label)
        if label != A["D"]["LONG"]:
            continue
        copies = [(np.arange(mesh.sink + 1), bank), (idx, twin)]
        A["compare"](copies)
        start = {
            str(int(h)): bank.words(int(h)).tobytes().hex()
            for h in np.flatnonzero(bank.credit + bank.debit)
        }
        rows = []
        for grants in ((9, 9, 0), (20, 9, 33, 0)):
            runs = A["fork"](copies, grants)
            b, r = runs[0][1], runs[1][1]
            shots = []
            for donor in grants:
                at = int(b.credit[donor] + b.debit[donor])
                word = A["release"](runs, donor, rev)
                A["compare"](runs)
                shots.append([[donor, at, 1], word])
            assert not b.remaining and not r.remaining
            books = {h: list(b.journal(h)) for h in (7, 18)}
            registered = {h: list(r.journal(int(idx[h]))) for h in (7, 18)}
            for j, h in enumerate((18, 7)):
                reports = [
                    e["latestForeignCredit"]
                    for e in registered[h]
                    if e["kind"] == "credit"
                ]
                assert reports == r.front[j, : b.credit[h]].tolist()
            rows.append(dict(shots=shots, ordinary=books, registered=registered))
        assert rev not in result
        result[rev] = dict(label=label, start=start, rows=rows)
    assert result[False] == result[True]
    return json.dumps(result[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    raw = acquire()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw
    print("Both orders and registrations agree.", sha256(raw).hexdigest())
