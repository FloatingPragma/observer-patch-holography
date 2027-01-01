"""Probe every qualifying opening and repeat the passive run with a different registration."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
K = run_path(str(HERE / "acquire.py"))
A, N, D, IDS = (K[k] for k in ("A", "N", "K", "IDS"))
OUT = HERE / "pulse.json.gz"


def take(a, idx, reg, hand, pair, first, u, pay, relay, m, rev):
    h = a.hand.copy()
    s = a.stock.copy()
    for i, v in enumerate(IDS):
        h[idx[v]] = hand[i]
        s[idx[v]] = int(v not in pair)
    b = N["reserve"](N["Settlement"](replace(a, stock=s, hand=h)), [idx[u]])
    A["FUND"](b, [idx[u]], reverse=rev)
    assert b.settled and not b.debit.any() and not b.credit.any()
    x, y = map(int, (idx[first], idx[59 - first]))
    n = D["C"]["T"]["BUDGET"]
    end = 2 * D["C"]["T"]["TURNS"]
    budget = {x: n, y: n}
    if m:
        i = int(idx[relay])
        budget[i] = 1
    r = N["reserve"](b, budget)
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: n}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y]
    t = 2 * m - int(first == pay) if m else end
    A["FUND"](r, {y: n}, limit=t - 1, reverse=rev)
    at = None
    if m:
        w = r.words(i).tolist()
        slot = 3 + list(a.priority[i]).index(idx[pay])
        assert w.count(slot) == m and w[-1] >= 3
        at = len(w)
        A["FUND"](r, [i], limit=end - t, reverse=rev)
        assert r.funding_log[i, at] == (1,)
    assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
    return [
        at,
        [r.words(idx[v]).tobytes().hex() for v in IDS],
        [r.front[j, : int(r.credit[idx[v]])].tolist() for j, v in enumerate(reg)],
    ]


def panel():
    for pr, pair, h, first in D["singles"]():
        home, near, far, _, _, other = D["outside"](pair)
        a = A["R"]["A"]["apparatus"](pr)
        for reg in ((8, 23), (40, 19)):
            b, idx = A["R"]["SWAP"](a, *reg)
            assert (
                b.bea == idx[reg[1]]
                and idx[reg[0]] == 0
                and all(a.address(u) == b.address(idx[u]) for u in IDS)
            )
            for u in pair:
                for pay, relay in (
                    ((other, far), (home, near)) if reg[0] == 40 else ((0, 0),)
                ):
                    for m in range(64, 68) if pay else (0,):
                        args = b, idx, reg, h, pair, first, u, pay, relay, m
                        rec = take(*args, False)
                        assert take(*args, True) == rec
                        yield [pr, pair, h, first, u, relay, m, *rec]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = list(panel())
    assert len(rows) == 360
    content = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(content).hexdigest())
    if "--record" in sys.argv:
        OUT.write_bytes(compress(content, mtime=0))
    assert content == decompress(OUT.read_bytes())
