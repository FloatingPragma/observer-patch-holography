"""Probe a spendable return at 38, preserving the eight original journals."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[6] / "relay_work"
S = run_path(str(BASE / "spans.py"))
A, N, IDS = (S[k] for k in ("A", "N", "IDS"))
Q = run_path(str(HERE / "acquire.py"))["S"]
PATH = HERE / "ping.json.gz"


def device(row, flip, even=38, odd=21):
    a = S["device"](row)
    p = a.priority.copy()
    assert tuple(p[21, :2]) == (38, 8)
    if flip:
        p[21, :2] = [8, 38]
    b, idx = A["R"]["SWAP"](replace(a, priority=p), even, odd)
    assert idx[even] == 0 and idx[odd] == b.bea
    return b, {u: int(idx[u]) for u in IDS}


def trial(lab, g, m, reverse):
    a, i = lab
    ordinary = g is None
    budget = {i[19]: 66, i[40]: 66}
    if not ordinary:
        budget[0] = 2
    r = N["reserve"](N["Settlement"](a), budget)
    fund = A["FUND"]
    fund(r, {i[40]: 66}, limit=1 + int(r.progress[0]) % 2, reverse=reverse)
    assert r.debit[i[40]] == 3 and not r.debit[i[19]]
    fund(r, {i[19]: 66}, limit=1, reverse=reverse)
    steps = 2

    def words():
        return [r.words(i[u]).tobytes().hex() for u in IDS]

    def price():
        before = words()
        paid, pages = Q["buy"](r, i, [38] * 6)
        assert words() == before
        return [len(r.words(0)), paid, pages]

    while r.credit[0] < 5:
        assert steps < 44
        r.advance(limit=1, reverse=reverse)
        steps += 1
    assert r.credit[0] == 5 and len(r.words(0)) == 8
    if g:
        fund(r, {0: g}, limit=0)
    r.advance(limit=1, reverse=reverse)
    assert len(r.words(0)) == 9 + (g or 0)
    if not ordinary and g < 2:
        fund(r, {0: 2 - g}, limit=0)
    if m:
        # Additional permissions only on these arms. Spend actual grants.
        Q["M"]["Lab"](r, i).command([0] * m)
    assert not r.remaining and r.credit[0] == 5
    first = price()
    r.advance(limit=1, reverse=reverse)
    assert r.credit[0] == 6
    second = price()
    r.advance(limit=44 - steps - 2, reverse=reverse)
    assert r.debit[i[40]] == r.debit[i[19]] == 66 and not r.settled
    grants = [[int(j), list(v)] for (h, j), v in r.funding_log.items() if h == 0]
    marks = [r.front[j, : int(r.credit[i[u]])].tolist() for j, u in enumerate((38, 21))]
    return [g, m, grants, first, second, words(), marks]


def capture():
    arms = [(None, 0)] + [(g, m) for g in range(3) for m in range(3 - g)]
    data = []
    for order in permutations((10, 38, 40)):
        for flip in (False, True):
            lab = device(order, flip)
            for g, m in arms:
                value = trial(lab, g, m, False)
                assert value == trial(lab, g, m, True)
                data.append([order, flip, *value])
    return json.dumps(data, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    raw = capture()
    print(sha256(raw).hexdigest())
    if sys.argv[1:]:
        with PATH.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(PATH.read_bytes()) == raw
