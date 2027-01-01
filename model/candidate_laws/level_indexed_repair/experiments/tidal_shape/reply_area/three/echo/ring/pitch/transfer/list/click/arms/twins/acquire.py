"""Fresh native sales and releases after clearance. Confirm both traversals."""

from dataclasses import replace
from gzip import decompress, compress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys
import json

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "protocol.py"))
R = run_path(str(HERE.parent / "register.py"))
N = R["N"]
RESERVE = N["reserve"]
FUND = N["advance_reserved"]
IDS = T["IDS"]
OUT = HERE / "books.json.gz"


def take(a, idx, hand, pair, fill, mark, rev, reporter=19):
    assert idx[40] == 0 and idx[reporter] == a.bea
    h = a.hand.copy()
    s = a.stock.copy()
    for i, u in enumerate(IDS):
        s[idx[u]] = int(u not in pair)
        h[idx[u]] = hand[i]
    bank = N["Settlement"](replace(a, stock=s, hand=h))
    bank = RESERVE(bank, [idx[u] for u in fill])
    FUND(bank, [idx[u] for u in fill], reverse=rev)
    assert (
        bank.settled
        and not bank.remaining
        and not bank.credit.any()
        and not bank.debit.any()
    )
    assert not bank.progress[0] % 2
    bills = []
    if pair == T["PAIR"]:
        for order in (pair, pair[::-1]):
            cash = RESERVE(bank, {int(idx[u]): 2 for u in pair})
            paid = []
            for u in order:
                i = int(idx[u])
                n = 0
                while not cash.debit[i]:
                    assert n < 2
                    FUND(cash, [i], reverse=rev)
                    n += 1
                    assert cash.settled
                assert cash.words(i).tolist() == [hand[IDS.index(u)]]
                paid.append([u, n, int(cash.words(i)[0])])
            assert int(cash.stock[a.sink] - bank.stock[a.sink]) == 2
            assert all(cash.stock[idx[u]] == 1 for u in IDS)
            assert not cash.credit.any() and cash.debit.sum() == 2
            bills.append(paid)
    budget = T["BUDGET"]
    funds = {int(idx[u]): budget for u in (19, 40)}
    b = RESERVE(bank, {**funds, int(idx[23]): int(mark > 0)})
    start = int(b.progress[0])
    end = 2 * T["TURNS"]
    first = 2 * mark - 1 if mark else end
    FUND(b, funds, limit=first, reverse=rev)
    grant = None
    if mark:
        slot = 3 + list(a.priority[idx[23]]).index(idx[40])
        entries = b.words(idx[23]).tolist()
        assert entries.count(slot) == mark and entries[-1] >= 3
        grant = len(entries)
        FUND(b, [int(idx[23])], limit=end - first, reverse=rev)
        assert b.funding_log[idx[23], grant] == (1,)
    assert not b.settled and not b.remaining and int(b.progress[0]) == start + end
    words = [b.words(idx[u]).tobytes().hex() for u in IDS]
    reports = [
        b.front[j, : int(b.credit[idx[u]])].tolist()
        for j, u in enumerate((40, reporter))
    ]
    return [bills, grant, words, reports]


def collect():
    for pr in (False, True):
        a = R["A"]["apparatus"](pr)
        b, idx = R["SWAP"](a, 40, 19)
        assert idx[40] == 0 and b.bea == idx[19]
        assert all(b.address(idx[u]) == a.address(u) for u in IDS)
        for spec in T["cases"]():
            result = take(b, idx, *spec, False)
            assert result == take(b, idx, *spec, True)
            yield [pr, *spec, *result]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.dumps(list(collect()), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    if "--record" in sys.argv:
        OUT.write_bytes(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw
