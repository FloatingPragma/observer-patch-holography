"""Register each payer separately. Price the two local cycles on fresh copies."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
from gzip import compress, decompress
from hashlib import sha256
import json
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "relay.py"))
S = run_path(str(Path(R["E"]["__file__"]).parent / "twins/sale.py"))
A = S["A"]
N = A["N"]
IDS = S["IDS"]
OUT = HERE / "pairs.json.gz"
WORK = HERE / "work.json.gz"


def cases():
    # Frozen paired menu. First is the sponsor that pays before the other.
    for pr in (False, True):
        for pair, rows in [
            (
                (10, 3),
                [
                    ("00000121", 19),
                    ("00022121", 40),
                    ("01000121", 40),
                    ("01001121", 19),
                    ("02101121", 40),
                ],
            ),
            (
                (21, 38),
                [
                    ("00020101", 40),
                    ("00021101", 19),
                    ("01021101", 40),
                    ("01022201", 19),
                    ("02020121", 19),
                ],
            ),
        ]:
            for word, first in rows:
                yield pr, pair, tuple(map(int, word)), first


def prepare(a, idx, hand, pair, source, rev):
    h, s = a.hand.copy(), a.stock.copy()
    for u, d in zip(IDS, hand, strict=True):
        h[idx[u]] = d
        s[idx[u]] = int(u not in pair)
    old = N["Settlement"](replace(a, stock=s, hand=h))
    cash = N["reserve"](old, [idx[source]])
    A["FUND"](cash, [idx[source]], reverse=rev)
    assert cash.settled and not cash.debit.any() and not cash.credit.any()
    return cash


def take(cash, idx, reg, first, far, relay, m, rev):
    a = cash.a
    x, y, i = map(int, (idx[first], idx[59 - first], idx[relay]))
    # Stop at the prescribed paid contacts. The work limits only stop service.
    bank = N["reserve"](cash, {x: 600, y: 600, **({i: 1} if m else {})})
    A["FUND"](
        bank, {x: 600}, limit=1 + (first - int(bank.progress[0])) % 2, reverse=rev
    )
    assert bank.debit[x] == 3 and bank.debit[y] == 0
    limit = 2 * m - int(first == far) if m else 320
    A["FUND"](bank, {y: 600}, limit=limit - 1, reverse=rev)
    cut = None
    if m:
        slot = 3 + list(a.priority[i]).index(idx[far])
        w = bank.words(i).tolist()
        assert w.count(slot) == m and w[-1] >= 3
        cut = len(w)
        A["FUND"](bank, [i], limit=320 - limit, reverse=rev)
        assert bank.funding_log[i, cut] == (1,)
    assert (
        bank.debit[x] == bank.debit[y] == 480
        and not bank.settled
        and not bank.remaining
    )
    words = [bank.words(idx[u]).tobytes().hex() for u in IDS]
    marks = [
        bank.front[j, : int(bank.credit[idx[u]])].tolist() for j, u in enumerate(reg)
    ]
    return cut, words, marks


def collect():
    costs = []
    records = []
    for pr, pair, hand, first in cases():
        if pair[0] == 21:
            home, near, relay, opp, far = 19, 8, 23, 3, 40
        else:
            home, near, relay, opp, far = 40, 23, 8, 38, 19
        base = A["R"]["A"]["apparatus"](pr)
        readers = (home, pair[0], opp)
        assert set(readers) == set(R["D"]["P"]["slots"](pr)[near])
        copies = []
        for payer in readers:
            reg = (payer, far) if payer % 2 == 0 else (far, payer)
            a, idx = A["R"]["SWAP"](base, *reg)
            assert idx[reg[0]] == 0 and idx[reg[1]] == a.bea
            assert all(a.address(idx[u]) == base.address(u) for u in IDS)
            copies.append((a, idx, reg))
        for m in (0, 66, 80, 81, 82, 83):
            for source in pair:
                marks = []
                ref = None
                for a, idx, reg in copies:
                    prev = None
                    for rev in (False, True):
                        cash = prepare(a, idx, hand, pair, source, rev)
                        if not m and home in reg:
                            orders = [
                                S["buy"](cash, idx, [u] * 3 + [v] * 3)
                                for u, v in (pair, pair[::-1])
                            ]
                            price = [pr, pair, hand, first, source, orders]
                            if not rev:
                                costs.append(price)
                            else:
                                assert costs[-1] == price
                        got = take(cash, idx, reg, first, far, relay, m, rev)
                        if not rev:
                            prev = got
                        else:
                            assert got == prev
                    slot, words, views = prev
                    if ref is None:
                        ref = slot, words
                    assert ref == (slot, words)
                    marks.append(views if reg[1] == far else views[::-1])
                records.append([pr, pair, hand, first, m, source, slot, words, marks])
    return records, costs


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    for path, data in zip((OUT, WORK), collect(), strict=True):
        raw = json.dumps(data, separators=(",", ":")).encode()
        print(path.name, len(raw), sha256(raw).hexdigest(), flush=True)
        if "--record" in sys.argv and not path.exists():
            path.write_bytes(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
