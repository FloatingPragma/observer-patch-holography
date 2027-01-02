"""Independent service, sender balances and matched recipient tests. No native imports."""

from bisect import bisect_right
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "read.py"))
L, D, X, V = T["L"], T["D"], T["X"], T["V"]
BIDS = [()] + [
    tuple(x + d for x in gates)
    for d in (0, 45)
    for gates in ((302,), (308,), (310,), (302, 310))
]
PREPS = ((), (34,), (37,), (34, 37))


def replay(initial, slots, lane, zero, prep, bids, *, total=675, finish=False):
    h, paid, _ = X["RUN"](D, slots, initial, prep)
    if paid:
        lane = paid[-1][0]
    stock = [0, total - zero] + [0] * 36
    credit = [0] * 38
    issued = [0] * 38
    rows = [bytearray() for _ in V]
    loads = {0: (2, zero), 32: (54, 2)}
    reports, cuts = [], []
    while any(stock) and (finish or issued[18] < 330):
        incoming = [set() for _ in range(39)]
        for u in range(lane, 38, 2):
            for _ in range(min(stock[u], 3)):
                k = h[u]
                incoming[D[u][k]].add(u)
                rows[u].append(248 + k)
                h[u] = (k + 1) % 3
                stock[u] -= 1
                issued[u] += 1
        lane ^= 1
        for v in range(lane, 38, 2):
            for j, u in enumerate(slots[v]):
                if u in incoming[v]:
                    credit[v] += 1
                    stock[v] += 1
                    rows[v].append(251 + j)
            if v == 18 and 11 in incoming[v]:
                reports.append([issued[18], credit[11]])
            if v in loads and credit[v] >= loads[v][0]:
                stock[v] += loads.pop(v)[1]
            if v == 11 and incoming[v] and issued[v] in bids:
                cuts.append([issued[v], credit[v]])
                stock[v] += 1
    assert finish or issued[18] >= 330
    assert not loads
    result = [
        [page for _, page in paid],
        {str(u): rows[u].hex() for u in V},
        reports,
        cuts,
    ]
    if finish:
        assert len(cuts) == len(bids) <= 1
        result.append({} if bids else X["replay"](h, slots, [11], lane)[2])
    return result


def burst(book, n):
    # A run continuing from the previous issue misses this intake.
    t = book.ticks[11]
    if t[n] == t[n - 1] + 1:
        return 0
    size = 0
    while t[n + size] == t[n] + size:
        size += 1
    for i in t[n : n + size]:
        v = D[11][book.rows[11][i - 1] - 248]
        k = book.sent[11][v].index(i)
        receipt = book.got[v][11][k]
        assert book.rows[v][receipt - 1] >= 251
    return size


def neighbours(book, j):
    # Only local signed contacts. All subscripts start at zero.
    sent = book.sent[14][13][80 + 4 * j]
    arrived = book.got[13][14][80 + 4 * j]
    assert sent > book.got[14][11][101 + 5 * j]
    leads = sent < book.got[14][13][81 + 4 * j]
    date = bisect_right(book.ticks[13], arrived) - 12 * j
    left, right = [
        bisect_right(book.ticks[0], book.got[0][11][r + 5 * j]) for r in (103, 104)
    ]
    return (leads, date, right - left)


def check_balance(book, reports):
    t = book.ticks[11]
    count = 0
    for i, (s, (at, c)) in enumerate(zip(book.sent[11][18], reports, strict=True), 1):
        assert s == t[3 * i - 1] and c == s - 3 * i
        assert at == bisect_right(book.ticks[18], book.got[18][11][i - 1])
        # Only compare complete runs. The prefix can end during a payout.
        if s + 3 > len(book.rows[11]):
            continue
        after = 0
        while s + after + 1 in t:
            after += 1
        assert after == c - 3 * i and 0 <= after <= 2
        count += 1
    return count


def compare(book, reports, prep, j):
    a, b = 34 in prep, 37 in prep
    assert neighbours(book, j) == (b, 246 - 2 * b, 6 - 3 * a)
    # No spare balance at 14 before the 11 receipt on B. Its very
    # next posting passes the only available unit on to 13.
    if b:
        received = book.got[14][11][101 + 5 * j]
        assert 2 * bisect_right(book.ticks[14], received) == received - 1
        assert book.sent[14][13][80 + 4 * j] == received + 1
        assert book.sent[11][14][101 + 5 * j] == book.ticks[11][304 + 15 * j]
    if a:
        assert book.sent[11][0][104 + 5 * j] == book.ticks[11][312 + 15 * j]
    k = 15 * j
    assert tuple(burst(book, n + k) for n in (302, 308, 310)) == (2 + b, 2, 2 + a)
    offsets = L["phase_reading"](reports, 240 + 12 * j, 0)
    assert [v for v in offsets if v < 12] == [p for p, f in ((1, b), (7, a)) if f]
    assert reports[100 + 5 * j] == [241 + 12 * j, 304 + 15 * j + b]
    assert reports[103 + 5 * j] == [247 + 12 * j, 312 + 15 * j + a]


def archive():
    raw = decompress((HERE.parent / "start.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "78d9274acc607335983425715109b1c91977c77f2c5576b6d8340156d8b60156"
    )
    counts = Counter()
    for flip, cold, _, trials in json.loads(raw):
        slots, _, _ = X["initial"](1744, flip, cold)
        for job, (_, _, reports, pages, _, _) in trials:
            prep = tuple(u for u, x in zip((34, 37), job[:2]) if x)
            g = L["Books"](slots, pages)
            for j in range(10):
                compare(g, reports, prep, j)
                counts[flip] += 1
    assert counts == {False: 500, True: 500}
    print("Earlier turns:", counts)


def test(cases, p):
    a, b = 34 in p, 37 in p
    g, r, cuts = cases[()]
    assert not cuts
    n = check_balance(g, r)
    for j in (0, 3):
        compare(g, r, p, j)
        m, q, z = (v + 15 * j for v in (302, 308, 310))
        for d, free in ((m, b), (q, False), (z, a)):
            funded, marks, paid = cases[d,]
            assert [v[0] for v in paid] == [d]
            assert burst(g, d) == 2 + free and burst(funded, d) == 3
            assert paid[0][1] == d + 2 + free
            # Check the same three recipients, and no increase over fifteen issues.
            for current in (g, funded):
                postings = current.ticks[11][d : d + 15]
                assert Counter(
                    D[11][current.rows[11][pos - 1] - 248] for pos in postings
                ) == {0: 5, 14: 5, 18: 5}
            assert g.rows[11][: paid[0][1] + d] == funded.rows[11][: paid[0][1] + d]
            if not free and d != q:
                direct = (100 if d == m else 103) + 5 * j
                assert marks[direct] == r[direct]
                phase = 1 if d == m else 7
                assert phase not in L["phase_reading"](marks, 240 + 12 * j, 0)
                if d == m:
                    assert neighbours(funded, j)[:2] == (True, 244)
                else:
                    assert neighbours(funded, j)[2] == 3
        # A scheduled admission only happens after an actual intake.
        assert cases[m, z][2][0][0] == m
        assert cases[m, z][2] == cases[m,][2]
        assert cases[m, z][0].rows == cases[m,][0].rows
        assert burst(cases[m, z][0], z) == 0
        assert burst(cases[z,][0], m) == 2 + b
    return n


def main():
    raw = decompress((HERE / "prompt.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "dec58f17df4ea3330adb217d0ee44d9a1072334369e129a0c10f1edbce299571"
    )
    panels = json.loads(raw)
    assert [x[0] for x in panels] == [False, True]
    tally = 0
    for flip, cold, trials in panels:
        slots, hand, lane = X["initial"](1744, flip, cold)
        indexed = {}
        for zero, p, bids, data in trials:
            assert data == replay(hand, slots, lane, zero, p, bids)
            _, pages, r, cuts = data
            key = (zero, tuple(p), tuple(bids))
            assert key not in indexed
            indexed[key] = L["Books"](slots, pages), r, cuts
        assert set(indexed) == set(product((368, 374, 350), PREPS, BIDS))
        for zero, p in product((368, 374, 350), PREPS):
            tally += test({bids: indexed[zero, p, bids] for bids in BIDS}, p)
    print(
        "216 prefixes, 144 separate prices, 48 two-gate tests. Complete direct reports:",
        tally,
    )
    archive()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
