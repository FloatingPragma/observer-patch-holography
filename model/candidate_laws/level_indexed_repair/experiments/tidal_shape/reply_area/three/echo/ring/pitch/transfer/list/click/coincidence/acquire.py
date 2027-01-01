"""Alternate early and late inputs using the two senders' own records."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CLICK = HERE.parent
WORK = run_path(str(CLICK / "scan/work/acquire.py"))
N = WORK["N"]
J = 2400
SEND = (21, 3)
ORDERS = (("11", "00", "10", "01"), ("00", "11", "01", "10"))
STARTS = (112, 192, 283)


def run(priority, order, reverse, middle=None):
    row, a = WORK["BASE"]["reps"](priority)
    ids = row["sites"]
    f = a.stock.copy()
    f[ids] = 1
    f[19] += J
    bank = N["reserve"](
        N["Settlement"](replace(a, stock=f, sources=[19])), {21: 26, 3: 27}
    )
    record = []
    bills = []

    def advance(count=1):
        bank.advance(limit=count, reverse=reverse)
        assert not bank.settled

    def until(people, credit):
        while any(bank.credit[u] < credit for u in people):
            advance()
        assert all(bank.credit[u] == credit and bank.words(u)[-1] >= 3 for u in people)

    def grant(u, k):
        record.append([u, int(bank.credit[u]), int(bank.debit[u]), k])
        N["advance_reserved"](bank, {u: k}, limit=0)

    def price():
        assert list(bank.words(19)[-3:]) == [0, 1, 2]
        bills.append([int(bank.debit[19]), WORK["price"](bank, ids, J)])

    for start, who, cut, amount in zip(
        STARTS, (3, 21, 3), (63, 188, 268), (1, 2, 2), strict=True
    ):
        until([who], cut)
        grant(who, amount)
        for j, pair in enumerate(middle if middle and start == 192 else order):
            until(SEND, start + 19 * j)
            prior = bank.debit.copy()
            for u, early in zip(SEND, pair, strict=True):
                if early == "1":
                    grant(u, 2)
            advance()
            for u, early in zip(SEND, pair, strict=True):
                if early == "0":
                    assert bank.debit[u] == prior[u] + 1 and bank.words(u)[-1] < 3
                    grant(u, 2)
            price()
            advance(2)
            price()
            advance(2)
            price()
    until(SEND, 359)
    assert not bank.remaining
    words = [bank.words(u).tobytes().hex() for u in ids]
    return dict(priority=priority, order=order, grants=record, bills=bills, words=words)


def measure(orders, file, middle=None):
    results = []
    for priority in (False, True):
        for order in orders:
            result = run(priority, order, False, middle)
            assert result == run(priority, order, True, middle)
            results.append(result)
        print(file, priority, len(orders), flush=True)
    body = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / file
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(body, mtime=0))
    assert body == decompress(path.read_bytes())
    print(sha256(body).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    measure([("11", "10", "00", "01")], "cross.json.gz", ORDERS[0])
    measure(ORDERS, "books.json.gz")
    measure([p for p in permutations(ORDERS[0]) if p not in ORDERS], "held.json.gz")
