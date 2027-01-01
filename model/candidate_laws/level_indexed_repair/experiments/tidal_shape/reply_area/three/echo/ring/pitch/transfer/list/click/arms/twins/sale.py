"""Buy equal complete turns, and hold out a donated formation for the pulse forecast."""

import ctypes
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
T = A["T"]
N = A["N"]
M = A["R"]["WORK"]["M"]
IDS = T["IDS"]
OUT = HERE / "sales.json.gz"
C = run_path(str(HERE / "check.py"))
FROZEN = "6ddbc9281022d8f2d2c81d63ebe9f02e6afb29f930e168530ab1af85b4912bb8"


def buy(bank, idx, order):
    ids = {u: int(idx[u]) for u in IDS}
    b = M["clone"](bank, ids, space=16, roster=IDS)
    b.front = np.pad(b.front, ((0, 0), (0, 16)))
    lab = M["Lab"](b, ids)
    before = b.debit + b.credit
    paid = []
    for u in order:
        ask = np.array([ids[u]], dtype=np.int32)
        n = 0
        while True:
            rc = lab.engine.mounted(
                ctypes.byref(lab.view),
                b.a.sink,
                b.a.bea,
                b.front.shape[1],
                ask.ctypes.data,
                1,
            )
            if rc == 0:
                break
            assert rc == 8 and n < 2
            lab.funds(u, 1)
            n += 1
        paid.append(n)
    assert b.stock[b.a.sink] - bank.stock[b.a.sink] == 2
    assert np.array_equal(b.hand, bank.hand)
    return [paid, lab.pages(before)]


def trial(a, idx, hand, rev):
    s = a.stock.copy()
    h = a.hand.copy()
    for u, d in zip(IDS, hand, strict=True):
        s[idx[u]] = int(u not in (21, 38))
        h[idx[u]] = d
    sales = []
    for grants in ([], [21], [38], [21, 38], [21, 21, 21]):
        listed = [idx[u] for u in grants]
        b = N["reserve"](N["Settlement"](replace(a, stock=s, hand=h)), listed)
        for u in listed:
            A["FUND"](b, [u], reverse=rev)
            assert b.settled
        if not listed:
            b.advance(reverse=rev)
        assert b.settled and not b.remaining
        if len(grants) == 3:
            assert b.words(idx[21]).tolist() == [0, 1]
            assert b.debit.sum() == 2 and b.credit.sum() == 1 and b.credit[idx[38]] == 1
        else:
            assert b.credit.sum() == b.debit.sum() == 0
        sales.append(
            [
                buy(b, idx, [21 if j in pos else 38 for j in range(6)])
                for pos in combinations(range(6), 3)
            ]
        )
    # Continue the fifth preparation, without any of its twenty purchases.
    paid = [b.words(idx[u]).tobytes().hex() for u in IDS]
    offers = {int(idx[u]): T["BUDGET"] for u in (40, 19)}
    start = int(b.progress[0])
    main = N["reserve"](b, offers)
    A["FUND"](main, offers, limit=2 * T["TURNS"], reverse=rev)
    assert (
        not main.settled
        and not main.remaining
        and main.progress[0] == start + 2 * T["TURNS"]
    )
    words = [main.words(idx[u]).tobytes().hex() for u in IDS]
    assert all(w.startswith(begin) for begin, w in zip(paid, words, strict=True))
    reports = [
        main.front[j, : int(main.credit[idx[u]])].tolist()
        for j, u in enumerate((40, 19))
    ]
    return [sales, paid, words, reports, start % 2]


def collect():
    expected = C["predict"]()
    assert C["digest"](expected) == FROZEN
    for pr in (False, True):
        a, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
        for hand in T["openings"]():
            x = trial(a, idx, hand, False)
            assert x == trial(a, idx, hand, True)
            yield [pr, hand, *x]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = json.dumps(list(collect()), separators=(",", ":")).encode()
    print(len(data), sha256(data).hexdigest(), flush=True)
    if "--record" in sys.argv:
        OUT.write_bytes(compress(data, mtime=0))
    assert decompress(OUT.read_bytes()) == data
