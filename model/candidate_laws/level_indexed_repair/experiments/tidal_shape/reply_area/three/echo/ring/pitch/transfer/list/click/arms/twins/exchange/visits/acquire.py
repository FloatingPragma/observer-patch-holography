"""Single extra payment to the source-side worker. Retain every late visit."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys
import json

HERE = Path(__file__).resolve().parent
K = run_path(str(HERE.parent / "acquire.py"))
A, N, D, IDS = (K[k] for k in ("A", "N", "K", "IDS"))
OUT = HERE / "books.json.gz"


def run(a, idx, hand, pair, first, u, amount, m, reverse, meter=None):
    h = a.hand.copy()
    s = a.stock.copy()
    for i, v in enumerate(IDS):
        h[idx[v]] = hand[i]
        s[idx[v]] = int(v not in pair)
    b = N["reserve"](N["Settlement"](replace(a, stock=s, hand=h)), [idx[u]])
    A["FUND"](b, [idx[u]], reverse=reverse)
    assert b.settled and not b.debit.any() and not b.credit.any()
    x, y = map(int, (idx[first], idx[59 - first]))
    n = D["C"]["T"]["BUDGET"]
    end = 2 * D["C"]["T"]["TURNS"]
    i = int(idx[pair[1]])
    budget = {x: n, y: n}
    if amount:
        budget[i] = amount
    r = N["reserve"](b, budget)
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: n}, limit=1 + offset, reverse=reverse)
    assert r.debit[x] == 3 and not r.debit[y]
    # Each threshold uses the selected worker's own receipt count.
    A["FUND"](r, {y: n}, limit=1, reverse=reverse)
    at = 2
    while r.credit[i] < m:
        assert at < end
        r.advance(limit=1, reverse=reverse)
        at += 1
    w = r.words(i).tolist()
    assert w[-1] >= 3 and sum(x >= 3 for x in w) == r.credit[i]
    if meter is not None:
        meter(r, idx, pair, first, i, amount, at, end, reverse)
    elif amount:
        A["FUND"](r, {i: amount}, limit=end - at, reverse=reverse)
    else:
        r.advance(limit=end - at, reverse=reverse)
    if amount:
        assert r.funding_log[i, len(w)] == (amount,)
    assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
    return [
        len(w),
        [r.words(idx[v]).tobytes().hex() for v in IDS],
        [r.front[j, : int(r.credit[idx[v]])].tolist() for j, v in enumerate((40, 19))],
    ]


def panel():
    for pr, pair, h, first in D["singles"]():
        a = A["R"]["A"]["apparatus"](pr)
        b, idx = A["R"]["SWAP"](a, 40, 19)
        assert idx[40] == 0 and idx[19] == b.bea
        for u in pair:
            for amount in (5, 0, 1, 4, 6):
                for m in (48, 61, 62, 63, 64, 81, 82, 83, 84) if amount == 5 else (48,):
                    args = b, idx, h, pair, first, u, amount, m
                    rec = run(*args, False)
                    assert rec == run(*args, True)
                    yield [pr, pair, h, first, u, amount, m, *rec]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = list(panel())
    assert len(rows) == 520
    content = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(content).hexdigest(), flush=True)
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(content, mtime=0))
    assert content == decompress(OUT.read_bytes())
