"""Two local grants during the same purchase. Retain the signed books in full."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FORK = run_path(str(HERE.parents[4] / "openRSI/switch/transit/intake/dial/fork/acquire.py"))
LAB = FORK["A"]
BUYERS = (0, 5, 12, 14, 25, 27, 29, 31, 44, 46, 50, 71)


def menu(arm):
    for priority in (0, 1):
        for gifts in ((), (0, 0)):
            for four, five in ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)):
                yield priority, gifts, four, five
    if arm == "B":
        for pair in combinations_with_replacement(BUYERS, 2):
            if pair != (0, 0):
                yield 0, pair, 0, 2
        for pair in combinations(BUYERS[:10], 2):
            yield 0, pair + (71,), 0, 2


def take(base, label, reverse, priority, gifts, four, five):
    row = FORK["L"]["SOURCE"][label]
    grants = {int(u): n for u, n in row["collar"]["grants"].items()}
    assert base.credit[18] == 57 and base.credit[233] == 0
    assert grants == dict.fromkeys(BUYERS, 7)
    for name, start in row["start"].items():
        u = int(name)
        assert start == [base.credit[u], base.debit[u], base.stock[u], base.hand[u]]
    grants[46] -= 1
    grants[14] += 1
    for buyer in gifts:
        grants[buyer] += 1
    bank = LAB["reserve"](base, grants)
    if priority:
        order = base.a.priority.copy()
        order[27] = order[27, ::-1].copy()
        bank.a = replace(bank.a, priority=order)
        bank.priority = order
    LAB["advance_reserved"](bank, grants, limit=0)
    for receipt, n in ((4, four), (5, five)):
        if not n:
            continue
        while bank.credit[233] < receipt:
            assert not bank.settled
            bank.advance(limit=1, reverse=reverse)
        assert bank.credit[233] == receipt
        extra = {233: n}
        bank = LAB["reserve"](bank, extra)
        LAB["advance_reserved"](bank, extra, limit=0)
    bank.advance(reverse=reverse)
    assert bank.settled and not bank.remaining
    start = base.credit + base.debit
    names = np.flatnonzero(bank.credit + bank.debit != start)
    words = {str(u): bank.words(u)[start[u]:].tobytes().hex() for u in names}
    extra = {}
    for u in names:
        if str(u) not in row["roster"]:
            extra[str(u)] = [
                base.a.near[u].tolist(), bank.priority[u].tolist(),
                [int(v[u]) for v in (base.credit, base.debit, base.stock, base.hand)],
            ]
    return dict(words=words, extra=extra, loss=int(bank.stock[base.a.sink]-base.stock[base.a.sink]))


def main():
    records = {}
    for _, reverse, label, base in FORK["L"]["OLD"]["S"]["openings"]():
        for arm, name in FORK["CASES"].items():
            if label != name:
                continue
            for priority, gifts, four, five in menu(arm):
                key = f"{arm}/{priority}/{four}{five}/" + "-".join(map(str, gifts))
                record = take(base, label, reverse, priority, gifts, four, five)
                group = records.setdefault(key, {})
                assert reverse not in group
                group[reverse] = record
    assert len(records) == 48 + 77 + 45
    assert all(row[False] == row[True] for row in records.values())
    raw = json.dumps({k: v[False] for k, v in records.items()},
                     sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "answer.json.gz"
    if "--record" in sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(len(records), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    main()
