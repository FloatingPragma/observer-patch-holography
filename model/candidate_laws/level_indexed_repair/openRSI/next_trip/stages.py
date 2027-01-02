"""Native comparison with no interior record supplied to either endpoint."""

from copy import deepcopy
from dataclasses import replace
from gzip import compress, decompress
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "direct.py"))
M = run_path(str(HERE / "mail.py"))
P, law = D["P"], M["LAW"]
advance, paid = M["ADVANCE"], M["PAID"]
senders, readers = D["REPORTERS"], D["END"]


def purchase(bank, grants, turns, listeners):
    start = bank.credit + bank.debit
    original, stock = bank.hand.copy(), bank.stock.copy()
    for i in range(turns):
        advance(bank, grants)
        assert bank.settled and np.array_equal(original, bank.hand)
        assert np.array_equal(stock[:-1], bank.stock[:-1])
        assert bank.stock[-1] - stock[-1] == len(grants)*(i+1)
    return [bank.words(h)[start[h]:].tobytes().hex() for h in listeners]


def received(raw):
    total = 0
    for w in bytes.fromhex(raw):
        if w & 7 >= 3:
            total |= w >> 3
    return total


def acquire():
    sites, src, previous, answers, tables, examples, cases = D["plan"]()
    opening = law["prepare"](202, seed=1522, stock=4, reverse_priority=True)
    warm = law["Settlement"](replace(opening, mask=opening.mask & np.uint8(0))).advance()
    assert warm.settled
    grants = P["boundary"](sites, warm.a.sink)
    trips = P["load"](P["ENV"] / "flight/trips.json.gz")
    a, b, c = D["LENGTHS"]
    homes = sorted({m for k, m in cases})
    root = law["reserve"](warm, [0, 3, 9, 4, 6, *homes, *grants * (a+b+c), 226])
    rows = []
    for k, m in cases:
        mask, donor = map(int, k.split("/"))
        bank = deepcopy(root)
        advance(bank, [donor, *(h for j, h in enumerate((9, 4, 6)) if mask & (1 << j))])
        assert bank.settled
        first = paid(root, bank)
        assert first == P["routes"](src[k]["source"])
        start = bank.credit + bank.debit
        advance(bank, [m])
        assert bank.settled and not bank.mask.any()
        second = P["routes"](previous[k, m])
        stamped = {
            str(h): bank.words(h)[start[h]:].tobytes().hex()
            for h in map(int, np.flatnonzero(bank.credit + bank.debit != start))
        }
        assert second == stamped
        local = {h: D["local"](first, stamped, h) for h in [95, 332, *senders, *readers]}
        for h in (95, 332):
            bank.mask[h] |= D["auxiliary"](h, local[h])
        relay = purchase(bank, grants, a, senders)
        aux = {h: received(raw) for h, raw in zip(senders, relay, strict=True)}
        assert set(aux.values()) == {examples[k, m][0]}
        end = []
        for stage, n in [("early", b), ("late", c)]:
            for h in senders:
                bank.mask[h] |= D["marks"](stage, h, local[h], aux[h])
            end.append(purchase(bank, grants, n, readers))
        for i, h in enumerate(readers):
            e, f = (received(books[i]) & 15 for books in end)
            assert tables[h][local[h], bool(e), e | f] == answers[k, m]
        start = bank.credit + bank.debit
        advance(bank, [226])
        assert bank.settled
        trip = {
            str(h): bank.words(h)[start[h]:].tobytes().hex()
            for h in map(int, np.flatnonzero(bank.credit + bank.debit != start))
        }
        assert P["routes"](trip) == P["routes"](trips[k][str(m)]["226"])
        rows.append([k, m, relay, end, P["digest"](trip)])
        print("Delivered", k, m, len(rows), flush=True)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    out = D["OUT"]
    data = P["raw"](acquire())
    print("Bytes and digest", len(data), P["sha256"](data).hexdigest(), flush=True)
    if "--record" in sys.argv and not out.exists():
        out.write_bytes(compress(data, mtime=0))
    assert data == decompress(out.read_bytes())
