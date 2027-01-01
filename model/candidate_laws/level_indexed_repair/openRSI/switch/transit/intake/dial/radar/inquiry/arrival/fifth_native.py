"""Release the fifth unit on opposite sides of a collector payment at 38."""

import json
import sys
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "ping_native.py"))
OUT = HERE / "fifth.json.gz"
A, N, IDS, Q = (P[k] for k in ("A", "N", "IDS", "Q"))


def lab(row, flip, turn, pair):
    a, i = P["device"](row, flip, *pair)
    p = a.priority.copy()
    w = i[38]
    assert tuple(p[w, :2]) == (i[23], i[21])
    if turn:
        p[w, :2] = [i[21], i[23]]
    return replace(a, priority=p), i


def series(lab, n, at, rev):
    dev, i = lab
    x, y, w = (i[u] for u in (40, 19, 38))
    count = 3 * (22 + 4 * n)
    r = N["reserve"](N["Settlement"](dev), {x: count, y: count, w: 5})
    f = A["FUND"]
    f(r, {x: count}, limit=1 + int(r.progress[0]) % 2, reverse=rev)
    assert r.debit[x] == 3 and not r.debit[y]
    f(r, {y: count}, limit=1, reverse=rev)
    steps = 2
    before = []
    for pos, dose in [(9, 4), (22, int(at == 22)), *([(23, 1)] if at == 23 else [])]:
        cut = pos + 6 * n
        while len(r.words(w)) < cut:
            assert steps < 2 * count // 3
            r.advance(limit=1, reverse=rev)
            steps += 1
        assert len(r.words(w)) == cut
        if dose:
            f(r, {w: dose}, limit=0)
            assert r.funding_log[w, cut] == (dose,)
            before.append([cut, int(r.credit[w]), dose])
        if pos == 22:
            assert r.credit[w] == 10 + 3 * n
            bill = Q["buy"](r, i, [38] * 6)
    r.advance(limit=2 * count // 3 - steps, reverse=rev)
    assert r.debit[x] == r.debit[y] == count and not r.remaining
    books = [r.words(i[u]).tobytes().hex() for u in IDS]
    marks = [
        r.front[j, : int(r.credit[v])].tolist() for j, v in enumerate((0, dev.bea))
    ]
    return before, bill, books, marks


def capture():
    data = []
    for row, flip, turn in product(
        permutations((10, 38, 40)), (False, True), (False, True)
    ):
        labs = [lab(row, flip, turn, (38, v)) for v in (21, 23)]
        for n, at in product((0, 2, 17, 100), (22, 23)):
            x, y = (series(device, n, at, False) for device in labs)
            assert [x, y] == [series(device, n, at, True) for device in labs]
            assert x[:-1] == y[:-1]
            data.append([row, flip, turn, n, *x, y[-1]])
    return json.dumps(data, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    raw = capture()
    print(len(json.loads(raw)), sha256(raw).hexdigest())
    if sys.argv[1:] and not OUT.exists():
        with OUT.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
