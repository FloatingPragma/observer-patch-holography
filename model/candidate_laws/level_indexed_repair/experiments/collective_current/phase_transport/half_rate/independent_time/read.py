"""Audit the work at each clock mark separately from the external timing proof."""
from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "clock.py"))
DATES = run_path(str(HERE / "calendars.py"))
LAB = CLOCK["LAB"]
DIGEST = "b3784a219ec5d289242a8d5f5db5165a320ba6ec05efb08562033a257c8adc1a"
EXPECTED = {"-": "1010", "b": "0101", "f": "0011", "o": "1100"}


def load():
    raw = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def bill(u, chart, offer):
    codes, books = offer
    assert len(codes) == 12 and 8 in codes and set(codes) <= {0, 8} and codes == sorted(codes)
    words = {int(k): bytes.fromhex(v) for k, v in books.items()}
    assert set(words) == {u, *chart[u][0]}
    jobs = words[u]
    assert len(jobs) == 12 and all(a % 8 == (jobs[0]%8+j) % 3 for j, a in enumerate(jobs))
    for k, v in enumerate(chart[u][0]):
        received = words[v]
        assert len(received) == 4 and all(w % 8 == chart[v][1].index(u)+3 for w in received)
        assert [j//8 for j in jobs if j % 8 == k] == [w//8 for w in received]
    return codes.count(8)


def phases(reader, chart, books, early, mode, n, offers, counts, limit):
    """Price all enrolled intakes, even after the first missed forecast."""
    u, companion, primary, secondary = reader
    stock = 2 + sum((q == u) - (p == u) for p, q, *_ in early)
    pos = 0
    first = 2*n
    bills = []
    for incoming, block in groupby(books[u], key=lambda a: a % 8 >= 3):
        ops = list(block)
        pos += len(ops)
        if not incoming:
            stock -= len(ops)
            assert stock == 1
            continue
        stock += len(ops)
        assert books[u][pos] % 8 < 3
        j = len(bills)
        payers = tuple(chart[u][1][a % 8-3] for a in ops)
        clock = (primary, secondary)[j % 2]
        price = 13-stock
        wanted = int(EXPECTED[mode][j % 4])
        if sorted(payers) != sorted([clock] + [companion]*wanted) or price != 11-wanted:
            first = min(first, j)
        if offers:
            cut, bid, extra = offers[j]
            assert pos == cut
            assert bill(u, chart, bid) == price
            assert bill(u, chart, extra) == price-1
            counts["purchases"] += 1
        if j < 2*limit and j < first:
            counts["later companion"] += payers[-1] != clock
        bills.append(price)
        if len(bills) == 2*n:
            break
    assert len(bills) == 2*n
    counts["marks"] += len(bills)
    return bills, first


def add_responses(surface, reader, chart, books, n, primary, secondary, calendars):
    """Relate both parts of one interval without assuming equal parts."""
    u, _, p, s = reader
    events = {}
    for v in (u, p, s):
        events.update(CLOCK["passages"](v, chart, books[v], n))
    for k in range(1, n+1):
        a, b = primary[k-1], secondary[k-1]
        loop = [(p, u, k), (u, s, k), (s, u, k), (u, p, k+1), (p, u, k+1)]
        walk = list(zip(loop, loop[1:]))
        if k == n:
            walk = walk[:2]
        for j, (entry, exit_) in enumerate(walk):
            term, history = events[entry, exit_]
            kind = (a, None, b, None)[j]
            key = u, j, kind
            assert surface["delay"].setdefault(key, term) == term
            # Verify the alternative dates also obey their timing premises.
            for index, dates in enumerate(calendars):
                lag = dates[exit_] - dates[entry]
                assert lag > 0
                past = history[-1:] if index == 2 else ()
                witness = (index, term, past)
                assert surface["witness"].setdefault(witness, lag) == lag
                if a == b:
                    # On the two single launches even the third clock works
                    # with no memory at all.
                    assert surface["single"].setdefault((index, term), lag) == lag
        if 2 <= k < n:
            surface["pairs"].add((u, a, b))


def compare_rates(measured, reference):
    # With memory of 2m previous turns discard the first m comparisons
    # (one comparison per two local turns).
    for i, visits in enumerate(measured):
        for m in range(len(visits)):
            example = CLOCK["key"](visits[m], 2*m)
            assert all(len(history) == 2*m for _, _, history in example)
            assert reference.setdefault((i, m), example) == example
            assert all(CLOCK["key"](v, 2*m) == example for v in visits[m:])


_PAYLOAD = bytes(k//8 for k in range(256))
_DROP = [bytes(k for k in range(256) if k % 8 != side) for side in range(6)]


def validate_release(chart, circuits, setting, row):
    early, raw, purchases = row
    assert [(p, q) for p, q, *_ in early] == list(LAB["opening"](circuits, setting))
    for p, q, issue, receipt, *_ in early:
        assert issue % 8 < 3 and chart[p][0][issue % 8] == q
        assert chart[q][1][receipt % 8-3] == p
        assert 3 <= receipt % 8 < 6 and issue // 8 == receipt // 8
    books = {int(u): bytes.fromhex(v) for u, v in raw.items()}
    assert set(books) == set(chart)
    # Check every complete contact, including the late tail after pricing.
    for u, (out, _) in chart.items():
        for i, v in enumerate(out):
            if v in chart:
                j = 3+chart[v][1].index(u)
                assert books[u].translate(_PAYLOAD, _DROP[i]) == books[v].translate(_PAYLOAD, _DROP[j])
    return books, purchases


def check():
    data = load()
    assert set(data) == {"202/0", "202/1", "5/0", "5/1"}
    for level, n in LAB["COUNT"].items():
        paths, readers, circuits, chart, _ = LAB["layout"](level)
        outside = {p for path in paths for p, _, _ in path}
        reference, counts = {}, Counter()
        surface = dict(delay={}, witness={}, single={}, pairs=set())
        for rev in (0, 1):
            trials = data[f"{level}/{rev}"]
            assert set(trials) == set(LAB["SETTINGS"])
            for setting, row in trials.items():
                books, purchases = validate_release(chart, circuits, setting, row)
                exterior = {u: books[u] for u in outside}
                measured = CLOCK["compare"](paths, circuits, chart, exterior, n)
                compare_rates(measured, reference)

                buy = level == 202 and setting in ("fff", "ofo")
                assert set(purchases) == ({str(u) for u, *_ in readers} if buy else set())
                bills = {}
                for reader, mode in zip(readers, setting, strict=True):
                    u = reader[0]
                    offers = purchases.get(str(u), [])
                    assert len(offers) == (2*n if buy else 0)
                    bills[u], first = phases(reader, chart, books, row[0], mode, n, offers, counts, n)
                    assert first == 2*n
                bits = {u: [11-v for v in prices[::2]] for u, prices in bills.items()}
                calendars = [DATES["dates"](paths, readers, chart, measured, n, delay, bits)
                             for delay in ((16, 16), (24, 24), (24, 16))]
                DATES["compare_books"](chart, books, calendars)
                for reader in readers:
                    u = reader[0]
                    secondary = [11-v for v in bills[u][1::2]]
                    add_responses(surface, reader, chart, books, n, bits[u], secondary, calendars)
        assert surface["pairs"] == {(u, a, b) for u, *_ in readers for a in (0, 1) for b in (0, 1)}
        assert counts["marks"] == 2*64*3*2*n
        assert counts["later companion"] == (0 if level == 202 else 512)
        assert counts["purchases"] == (144 if level == 202 else 0)
        print(level, dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
