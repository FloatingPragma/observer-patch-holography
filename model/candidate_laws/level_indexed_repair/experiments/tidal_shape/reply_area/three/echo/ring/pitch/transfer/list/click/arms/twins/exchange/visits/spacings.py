"""Two local deposits for matched issue pairs at four different senders."""

from dataclasses import replace
from gzip import decompress, compress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EXCHANGE = HERE.parent
M = run_path(str(EXCHANGE / "pulse.py"))
A, N, D, IDS = (M[k] for k in ("A", "N", "D", "IDS"))
OUT = HERE / "spacings.json.gz"
TRIALS = ((25, 5), (37, 5), (55, 5), (73, 5), (25, 0))


def release(a, idx, pair, hand, first, original, at, second, rev):
    h = a.hand.copy()
    s = a.stock.copy()
    for i, v in enumerate(IDS):
        h[idx[v]] = hand[i]
        s[idx[v]] = int(v not in pair)
    b = N["reserve"](N["Settlement"](replace(a, stock=s, hand=h)), [idx[original]])
    A["FUND"](b, [idx[original]], reverse=rev)
    assert b.settled and not b.debit.any() and not b.credit.any()
    x, y = map(int, (idx[first], idx[59 - first]))
    n = D["C"]["T"]["BUDGET"]
    end = 2 * D["C"]["T"]["TURNS"]
    budget = {x: n, y: n, **{int(idx[u]): 3 + second for u in pair}}
    r = N["reserve"](b, budget)
    offset = (first - int(r.progress[0])) % 2
    A["FUND"](r, {x: n}, limit=1 + offset, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y]
    A["FUND"](r, {y: n}, limit=1, reverse=rev)
    current = 2
    stops = []
    for threshold, size in ((at, 3), (at + 24, second)):
        needed = set(pair)
        while needed:
            pending = {}
            for u in sorted(needed):
                i = int(idx[u])
                if r.credit[i] < threshold:
                    continue
                word = r.words(i).tolist()
                assert word[-1] >= 3 and sum(t >= 3 for t in word) == r.credit[i]
                assert (
                    sum(
                        t >= 3
                        for t in word[
                            : max(
                                [j + 1 for j, t in enumerate(word) if t < 3], default=0
                            )
                        ]
                    )
                    < threshold
                )
                if size:
                    pending[i] = size
                stops.append((u, threshold, size, len(word)))
                needed.remove(u)
            assert current < end
            if pending:
                A["FUND"](r, pending, limit=1, reverse=rev)
            else:
                r.advance(limit=1, reverse=rev)
            current += 1
    r.advance(limit=end - current, reverse=rev)
    for u, _, size, w in stops:
        if size:
            assert r.funding_log[int(idx[u]), w] == (size,)
    assert not r.remaining and not r.settled and r.debit[x] == r.debit[y] == 480
    return [
        sorted(stops),
        [r.words(idx[v]).tobytes().hex() for v in IDS],
        [r.front[j, : int(r.credit[idx[v]])].tolist() for j, v in enumerate((40, 19))],
    ]


def panel():
    for key in D["singles"]():
        a, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](key[0]), 40, 19)
        for src in key[1]:
            for at, second in TRIALS:
                args = a, idx, *key[1:], src, at, second
                r = release(*args, False)
                assert r == release(*args, True)
                yield [*key, src, at, second, *r]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = list(panel())
    assert len(rows) == 200
    raw = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(raw).hexdigest())
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
