"""Settle, measure on copies, then let one sponsor pay before the other."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
K = run_path(str(HERE / "panel.py"))
S = run_path(str(HERE.parent / "sale.py"))
A = S["A"]
N = A["N"]
IDS = K["IDS"]
OUT = HERE / "books.json.gz"


def trial(a, idx, pair, hand, prep, rev):
    h = a.hand.copy()
    s = a.stock.copy()
    for i, u in enumerate(IDS):
        h[idx[u]] = hand[i]
        s[idx[u]] = int(u not in pair)
    dep = [int(idx[u]) for u in K["deposits"](pair)[prep]]
    b = N["reserve"](N["Settlement"](replace(a, stock=s, hand=h)), dep)
    for v in dep:
        A["FUND"](b, [v], reverse=rev)
        assert b.settled
    if not dep:
        b.advance(reverse=rev)
    assert b.settled and not b.remaining
    init = [b.words(idx[u]).tobytes().hex() for u in IDS]
    jobs = [S["buy"](b, idx, [i] * 3 + [j] * 3) for i, j in (pair, pair[::-1])]
    results = []
    for first, other in ((40, 19), (19, 40)):
        x, y = int(idx[first]), int(idx[other])
        n = K["C"]["T"]["BUDGET"]
        r = N["reserve"](b, {x: n, y: n})
        offset = (first - int(r.progress[0])) % 2
        A["FUND"](r, {x: n}, limit=1 + offset, reverse=rev)
        assert r.debit[x] == 3 and r.debit[y] == 0 and r.credit[x] == r.credit[y] == 0
        A["FUND"](r, {y: n}, limit=2 * K["C"]["T"]["TURNS"] - 1, reverse=rev)
        assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
        raw = [r.words(idx[u]).tobytes().hex() for u in IDS]
        assert all(w.startswith(j) for w, j in zip(raw, init, strict=True))
        reports = [
            r.front[k, : int(r.credit[idx[u]])].tolist() for k, u in enumerate((40, 19))
        ]
        results.append([[w[len(j) :] for w, j in zip(raw, init, strict=True)], reports])
    return [init, jobs, results]


def panel():
    for pr in (False, True):
        a, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
        for pair in K["PAIRS"]:
            for hand in K["openings"](pair):
                for prep in range(5):
                    args = a, idx, pair, hand, prep
                    row = trial(*args, False)
                    assert trial(*args, True) == row
                    yield [pr, pair, hand, prep, *row]
            print(pr, pair, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = json.dumps(list(panel()), separators=(",", ":")).encode()
    print(len(data), sha256(data).hexdigest())
    if "--record" in sys.argv:
        OUT.write_bytes(compress(data, mtime=0))
    assert data == decompress(OUT.read_bytes())
