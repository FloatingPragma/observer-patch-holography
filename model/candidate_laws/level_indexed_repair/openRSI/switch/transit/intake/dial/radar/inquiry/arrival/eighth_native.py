"""Test the order forecast on ordinary payments with all sixteen passive registrations."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "ping_native.py"))
A, N, IDS, Q = (P[k] for k in ("A", "N", "IDS", "Q"))
PATH = HERE / "eighth.json.gz"


def run(lab, amount, reverse):
    a, idx = lab
    x, y, w = (idx[u] for u in (40, 19, 38))
    funds = {x: 66, y: 66}
    if amount:
        funds[w] = amount
    r = N["reserve"](N["Settlement"](a), funds)
    fund = A["FUND"]
    fund(r, {x: 66}, limit=1 + int(r.progress[0]) % 2, reverse=reverse)
    assert r.debit[x] == 3 and not r.debit[y]
    fund(r, {y: 66}, limit=1, reverse=reverse)
    steps = 2
    while len(r.words(w)) < 9:
        assert steps < 44
        r.advance(limit=1, reverse=reverse)
        steps += 1
    assert r.credit[w] == 5 and len(r.words(w)) == 9
    if amount:
        fund(r, {w: amount}, limit=0)
        assert r.funding_log[w, 9] == (amount,)
    bill = Q["buy"](r, idx, [38] * 6)
    r.advance(limit=44 - steps, reverse=reverse)
    assert r.debit[x] == r.debit[y] == 66 and not r.remaining
    books = [r.words(idx[u]).tobytes().hex() for u in IDS]
    marks = [r.front[j, : int(r.credit[v])].tolist() for j, v in enumerate((0, a.bea))]
    return bill, books, marks


def capture():
    eighth, ninth = [], []
    extras = [
        p
        for p in product((8, 10, 38, 40), (3, 19, 21, 23))
        if p not in ((38, 21), (40, 23))
    ]
    for row, flip in product(permutations((10, 38, 40)), (False, True)):
        labs = [P["device"](row, flip, *pair) for pair in [(38, 21), (40, 23), *extras]]
        for amount in range(7):
            trials = [run(lab, amount, False) for lab in labs]
            assert trials == [run(lab, amount, True) for lab in labs]
            x, y, *other = trials
            assert all(z[:2] == x[:2] for z in trials)
            eighth.append([row, flip, amount, *x, y[2]])
            ninth.append(
                [
                    row,
                    flip,
                    amount,
                    [[*pair, *z[2]] for pair, z in zip(extras, other, strict=True)],
                ]
            )
    for data, path in [(eighth, PATH), (ninth, HERE / "ninth.json.gz")]:
        raw = json.dumps(data, separators=(",", ":")).encode()
        print(path.name, sha256(raw).hexdigest())
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    capture()
