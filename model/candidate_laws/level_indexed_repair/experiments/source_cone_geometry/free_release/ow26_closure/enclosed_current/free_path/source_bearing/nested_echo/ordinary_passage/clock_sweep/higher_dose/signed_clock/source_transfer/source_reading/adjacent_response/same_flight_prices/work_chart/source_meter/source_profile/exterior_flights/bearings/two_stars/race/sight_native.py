"""Read six passive reports, the first payment and four ordinary work columns."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
S = run_path(str(HERE.parent / "sky/acquire.py"))
R = run_path(str(HERE / "read.py"))
PAIRS = ((0, 9), (2, 7), (16, 9), (18, 7), (18, 9), (20, 7))
Q = 2880


def price(runs):
    b = A["fork"](runs[:1], [52] * 3)[0][1]
    cut = b.credit + b.debit
    assert b.stock[52] == 1
    for _ in range(3):
        A["step"](b, [52], limit=0)
        assert S["WORK"]["mounted"](b, [52]) == 0
    return S["P"]["suffix"](b, cut)


def reports(runs):
    out = {"7": [], "9": []}
    b = runs[0][1]
    for (a, v), (idx, twin) in zip(PAIRS, runs[1:], strict=True):
        assert idx[a] == 0 and twin.a.bea == v
        h = 16 - v
        issues = {
            json.dumps(e["contact"]): R["tick"](e)
            for e in b.journal(a)
            if e["kind"] == "debit"
        }
        for e in b.journal(h):
            if e["kind"] != "credit" or R["tick"](e) < {7: 132, 9: 70}[h]:
                continue
            c = issues.get(json.dumps(e["contact"]))
            if c is not None:
                assert c > 0
                out[str(h)].append(
                    [R["tick"](e), a, e["contact"][2], c, int(twin.front[0, c - 1])]
                )
    return {k: sorted(rows) for k, rows in out.items()}


def receipt(copies, grant, target, rev, expected):
    runs = A["fork"](copies, [grant])
    b = runs[0][1]
    start = b.credit + b.debit
    assert b.credit[18] == target - 1
    A["step"](b, [grant], limit=0, reverse=rev)
    while b.credit[18] < target:
        assert not b.settled
        b.advance(limit=1, reverse=rev)
    assert b.credit[18] == target and b.stock[18] == 2 and not b.remaining
    prefix = S["P"]["suffix"](b, start)
    cut = b.credit + b.debit
    sales = {}
    for h in S["HOMES"]:
        row = S["survey"](b, h, Q, rev)
        row["counts"] = {k: row["counts"][k] for k in row["books"]}
        sales[str(h)] = row
    b.advance(reverse=rev)
    assert b.settled and S["P"]["suffix"](b, start) == expected
    blank = S["P"]["suffix"](b, cut)
    for idx, twin in runs[1:]:
        A["step"](twin, [int(idx[grant])], reverse=rev)
    A["compare"](runs)
    return runs, dict(prefix=prefix, blank=blank, sales=sales)


def capture():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    previous = json.loads(raw)
    stored = A["S"]["P"]["load"](A["D"]["OLD"] / "books.json.gz")["pairs"]
    result = {False: {}, True: {}}
    peers = [A["peer_openings"](*pair) for pair in PAIRS]
    for ordinary, *twins in zip(A["S"]["sources"](), *peers, strict=True):
        mesh, rev, label, source, _ = ordinary
        copies = [(np.arange(mesh.sink + 1), source)]
        for idx, r, key, b in twins:
            assert (r, key) == (rev, label)
            copies.append((idx, b))
        A["compare"](copies)
        trained = A["fork"](copies, [7, 20] * 20)
        for i, shot in enumerate(stored[label]["train"]["shots"][:40]):
            assert A["release"](trained, (7, 20)[i % 2], rev) == shot["books"]
        A["compare"](trained)
        result[rev][label] = {}
        for donor in (33, 52):
            row = previous[label][f"21-{donor}-1"]
            buy, signal, ref = row["words"]
            runs = A["fork"](trained, [donor])
            assert A["release"](runs, donor, rev) == buy
            A["compare"](runs)
            bid = price(runs)
            runs, first = receipt(runs, 7, 104, rev, signal)
            runs, last = receipt(runs, 20, 107, rev, ref)
            for key, journal in row["journals"].items():
                assert (
                    json.loads(json.dumps(list(runs[0][1].journal(int(key)))))
                    == journal
                )
            result[rev][label][str(donor)] = dict(
                price=bid, reports=reports(runs), first=first, last=last
            )
            print(label, rev, donor, "two cuts and six registrations", flush=True)
    assert result[False] == result[True]
    return json.dumps(result[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    raw = capture()
    path = HERE / "sight.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
