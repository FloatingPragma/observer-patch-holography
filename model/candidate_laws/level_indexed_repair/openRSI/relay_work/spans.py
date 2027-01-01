"""Change only 23's intake order and split six grants at 38."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "spend.py"))
A, N, IDS = (S[k] for k in ("A", "N", "IDS"))
SHIFTS = (0, 2, 17, 100)


def device(row):
    a = A["R"]["A"]["apparatus"](True)
    assert 0 not in IDS and a.bea not in IDS
    priority = a.priority.copy()
    assert set(priority[23]) == set(row)
    priority[23] = row
    h, s = a.hand.copy(), a.stock.copy()
    for u, d in zip(IDS, map(int, "00020001"), strict=True):
        h[u], s[u] = d, int(u != 38)
    return replace(a, priority=priority, hand=h, stock=s)


def trial(device, n, first, rev):
    stop = 2*(22+4*n)
    budget = 3*(stop//2)
    r = N["reserve"](N["Settlement"](device), {19: budget, 40: budget, 38: 6})
    offset = int(r.progress[0]) % 2
    A["FUND"](r, {40: budget}, limit=1+offset, reverse=rev)
    assert r.debit[40] == 3 and not r.debit[19]
    A["FUND"](r, {19: budget}, limit=1, reverse=rev)
    services = 2
    cuts = []
    for j, amount in enumerate((first, 6-first)):
        mark = 7+3*n+j
        while r.credit[38] < mark:
            assert services < stop
            r.advance(limit=1, reverse=rev)
            services += 1
        assert r.credit[38] == mark and r.words(38)[-1] >= 3
        cuts.append(int(r.debit[38])+mark)
        A["FUND"](r, {38: amount}, limit=0, reverse=rev)
    r.advance(limit=stop-services, reverse=rev)
    assert r.debit[40] == r.debit[19] == budget and not r.remaining
    return [cuts, [r.words(u).tobytes().hex() for u in IDS]]


def record():
    data = []
    for row in permutations((10, 38, 40)):
        a = device(row)
        for n in SHIFTS:
            for first in range(7):
                x = trial(a, n, first, False)
                assert x == trial(a, n, first, True)
                data.append([row, n, first, *x])
    raw = json.dumps(data, separators=(",", ":")).encode()
    print(len(data), sha256(raw).hexdigest())
    path = HERE / "spans.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    record()
