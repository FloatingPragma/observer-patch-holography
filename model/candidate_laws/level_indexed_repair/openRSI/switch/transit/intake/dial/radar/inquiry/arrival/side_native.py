"""Register six pairs and intervene at three local thresholds of 38."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
OUT = HERE / "side.json.gz"


def take(lab, cut, dose, reverse):
    a, idx = lab
    hand = (0, 0, 0, 2, 0, 0, 0, 1)
    b = A["prepare"](a, idx, hand, (21, 38), 21, reverse)
    x, y, p = map(int, (idx[40], idx[19], idx[38]))
    fund = A["A"]["FUND"]
    bank = A["N"]["reserve"](b, {x: 600, y: 600, **({p: dose} if dose else {})})
    fund(bank, {x: 600}, limit=1 + int(bank.progress[0]) % 2, reverse=reverse)
    assert bank.debit[x] == 3 and bank.debit[y] == 0
    fund(bank, {y: 600}, limit=1, reverse=reverse)
    steps = 2
    while len(bank.words(p)) < cut:
        bank.advance(limit=1, reverse=reverse)
        steps += 1
        assert steps < 100
    assert len(bank.words(p)) == cut and bank.words(p)[10] == 0
    assert bank.a.near[p, 0] == idx[23]
    fund(bank, {p: dose} if dose else {}, limit=320 - steps, reverse=reverse)
    assert (
        not bank.remaining
        and not bank.settled
        and bank.debit[x] == bank.debit[y] == 480
    )
    if dose:
        assert bank.funding_log[p, cut] == (dose,)
    return [
        [bank.words(idx[v]).tobytes().hex() for v in A["IDS"]],
        [
            bank.front[i, : int(bank.credit[u])].tolist()
            for i, u in enumerate((0, a.bea))
        ],
    ]


def collect():
    for pr in (False, True):
        base = A["A"]["R"]["A"]["apparatus"](pr)
        labs = {}
        for even in (10, 38, 40):
            for odd in (23, 19):
                a, idx = A["A"]["R"]["SWAP"](base, even, odd)
                assert idx[even] == 0 and idx[odd] == a.bea
                assert all(a.address(idx[v]) == base.address(v) for v in A["IDS"])
                labs[even, odd] = a, idx
        for cut in (11, 12, 13):
            for dose in range(7):
                words = None
                marks = []
                for (even, odd), lab in labs.items():
                    books, view = take(lab, cut, dose, False)
                    assert [books, view] == take(lab, cut, dose, True)
                    if words is None:
                        words = books
                    assert books == words
                    marks.append([even, odd, view])
                yield [pr, cut, dose, words, marks]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    raw = json.dumps(list(collect()), separators=(",", ":")).encode()
    print(sha256(raw).hexdigest())
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
