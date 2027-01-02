"""Price each purchase, then buy the jobs together and test other preparations."""

from bisect import bisect_right
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "meter.py"))
X, C, F, D = M["X"], M["C"], M["F"], M["D"]
V, STARTS, NONE = M["V"], M["STARTS"], M["NONE"]
RAW = "2db7b109743f47a00928e9fcd156c95f39add8e0d8a0059ef2dbfc2b48157ac7"


def pulses(r, j):
    out = []
    for i, (date, credit) in enumerate(r):
        if not 120 + 12 * j <= date < 132 + 12 * j:
            continue
        a, b = r[i - 2][1], r[i - 1][1]
        if credit - b == 5 or (b - a, credit - b) == (4, 3):
            out.append((date - 12 * j, i + 1 - 5 * j))
    return out


def trace(slots, p, data, j):
    _, cuts, pages, r = data
    book = C["Books"](slots, pages)
    b, a = int(37 in p), int(34 in p)
    assert cuts == [
        [154 + b + 15 * j, 152 + 15 * j],
        [124 - b + 12 * j, 122 + 12 * j],
        [162 + a + 15 * j, 160 + 15 * j],
        [130 + 12 * j, 127 + a + 12 * j],
    ]

    def arrival(u, v, k):
        return bisect_right(book.ticks[v], book.got[v][u][k - 1])

    assert arrival(29, 14, 30 + 3 * j) == 121 + 12 * j - 2 * b
    assert arrival(14, 11, 41 + 4 * j) == 154 + 15 * j - 2 * b
    assert arrival(14, 11, 43 + 4 * j) == 162 + 15 * j - 2 * a
    assert book.got[14][29][29 + 3 * j] < book.sent[14][11][40 + 4 * j]
    # On both marked and unmarked controls, how many issues can 18 fund?
    for n, size in [(51 + 5 * j, 1), (54 + 5 * j, 3 - int(33 in p))]:
        i = book.got[18][11][n - 1]
        w = book.rows[18]
        while w[i] >= 251:
            i += 1
        assert all(x < 251 for x in w[i : i + size]) and w[i + size] >= 251
    assert pulses(r, j) == [
        (t, n) for present, t, n in ((b, 121, 51), (a, 127, 54)) if present
    ]
    signs = "".join("+" if x >= 251 else str(x - 248) for x in book.rows[11])
    start = 301 + 30 * j
    marks = [
        k
        for k in range(start, start + 30)
        if signs[k - 7 : k] in ("++12+++", "+20+++1")
    ]
    expected = []
    for present, m, n, k in [(b, 308, 51, 41), (a, 323, 54, 43)]:
        if not present:
            continue
        mark = m + 30 * j
        expected.append(mark)
        i = n - 1 + 5 * j
        assert book.sent[11][18][i - 1] < mark <= book.sent[11][18][i]
        tick = k + 4 * j
        for u, t in [(11, mark), (18, book.got[18][11][i])]:
            assert book.bounds(book.bracket(u, t), 14, book.sent[14][11]) == (
                tick,
                tick,
            )
    assert marks == expected
    return len(marks)


def jobs(slots, p, j, panel, answers):
    price = M["expected"](p)
    assert answers[NONE] == price
    assert len(answers) == 81
    assert M["cheapest"](answers, (0, 1)) == [price[:2] + (0, 0)]
    assert M["cheapest"](answers, (2, 3)) == [(0, 0) + price[2:]]
    low = M["cheapest"](answers)
    assert low == (
        [(0, 2, 0, 0)] if 37 in p else ([price, (1, 2, 0, 0)] if 34 in p else [price])
    )
    assert set(panel) == {
        NONE,
        *M["SINGLES"],
        price,
        price[:2] + (0, 0),
        (0, 0) + price[2:],
        *low,
    }
    for bids, data in panel.items():
        F["measuring"](data[2], slots, data[3])
        assert M["purchases"](slots, data, j, confirm=True) == answers[bids]
    for k in range(4):
        for n in range(3):
            bids = tuple(n if i == k else 0 for i in range(4))
            assert answers[bids][k] == max(0, price[k] - n)
    assert answers[price] == NONE
    if not p:
        assert pulses(panel[1, 0, 0, 0][3], j) == [(127, 54)]
    if 37 in p:
        assert pulses(panel[0, 2, 0, 0][3], j) == [(121, 51), (127 + int(33 in p), 54)]
    if p == (34,):
        assert not pulses(panel[price][3], j)
    return trace(slots, p, panel[NONE], j)


def distinguish(groups, slots):
    # A retrospective discrimination. 18 already has the date before
    # posting 263 at 14, so this is a later readout rather than a forecast.
    for j, n in product((0, 6), (264, 426)):
        baseline = groups[(37,), j, n]
        for p in ((33, 37), (37, 33)):
            other = groups[p, j, n]
            w = baseline[NONE][2]["14"]
            assert w == other[NONE][2]["14"] and len(w) // 2 == 364 + 24 * j
            for units, i in [(1, 263), (2, 274)]:
                bid = (0, units, 0, 0)
                for late, panel in enumerate((baseline, other)):
                    _, _, pages, r = panel[bid]
                    book = C["Books"](slots, pages)
                    row = book.rows[14]
                    assert Counter(row) == Counter(
                        bytes.fromhex(baseline[bid][2]["14"])
                    )
                    assert (row[i - 1 + 24 * j] >= 251) == bool(late)
                    m = 53 + 5 * j
                    assert r[m] == [127 + 12 * j + late, 162 + 15 * j + units]
                    if units == 1:
                        assert (
                            book.front(18, book.got[18][11][m], True)[14] <= i + 24 * j
                        )
                        assert pulses(r, j) == [(121, 51), (130, 55)]
        assert groups[(34, 37), j, n][0, 1, 0, 0][3][53 + 5 * j][0] == 127 + 12 * j
        assert (
            bytes.fromhex(groups[(34, 37), j, n][0, 1, 0, 0][2]["14"])[262 + 24 * j]
            >= 251
        )


def native():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == RAW
    tables = {}
    for pr, (flip, cold, records) in zip((False, True), json.loads(raw), strict=True):
        assert flip == pr and len(records) == 292
        slots, h0, lane = X["initial"](1744, flip, cold)
        groups = defaultdict(dict)
        for prep, j, n, bids, (setup, data) in records:
            h, turn = h0, lane
            for v, stage in zip(prep, setup, strict=True):
                h, turn, observed = X["replay"](h, slots, [v], turn)
                assert observed == stage
            assert M["serve"](h, slots, n, j, bids) == data
            p = tuple(prep)
            panel = groups[p, j, n]
            assert tuple(bids) not in panel
            panel[tuple(bids)] = data
            # Intake priority only permutes received bytes. Larger stock at a
            # still fully paying reserve changes no payout here. Check this
            # directly for all archived bids and use the same 81-case table.
            if (p, j) not in tables:
                tables[p, j] = M["search"](h, slots, j)
        assert set(groups) == set(product(STARTS, (0, 6), (264, 426)))
        count = sum(
            jobs(slots, p, j, panel, tables[p, j])
            for (p, j, n), panel in groups.items()
        )
        assert count == 32
        distinguish(groups, slots)
        print(
            "Priority",
            flip,
            len(records),
            "paid or control copies",
            len(groups) * 4,
            "prices",
            count,
            "pulses",
        )


def survey():
    slots, h0 = M["initial"]()
    counts = Counter()
    rivals = {}
    for p in [()] + [(u,) for u in V] + list(combinations_with_replacement(V, 2)):
        h = X["RUN"](D, slots, h0, p)[0]
        data = M["serve"](h, slots, 264, 0, NONE)
        d = M["purchases"](slots, data, 0)
        marks, arrived = F["measuring"](data[2], slots, data[3])
        if p in ((23, 34), (34, 34), (37, 37), (13,)):
            print("Control", p, marks, arrived, "prices", d)
        for b, a in product((0, 1), repeat=2):
            exp = [
                (m + 30 * j, t + 12 * j, i + 5 * j)
                for j in range(4)
                for on, m, t, i in ((b, 308, 121, 51), (a, 323, 127, 54))
                if on
            ]
            if [q for q, _ in arrived] != [t for m, t, i in exp]:
                continue
            assert arrived == [(t, i) for m, t, i in exp]
            send = marks == [(m, i) for m, t, i in exp]
            ok = d == (1 - b, 1 + b, 1 - a, a)
            for k in range(1 + int(send)):
                counts[k, b, a, 0] += 1
                counts[k, b, a, 1] += int(ok)
                if not ok:
                    rivals.setdefault((k, b, a), (p, d))
    table = [
        [[counts[k, b, a, y] for y in range(2)] for b, a in product((0, 1), repeat=2)]
        for k in range(2)
    ]
    assert table == [
        [[242, 38], [138, 6], [31, 6], [1, 1]],
        [[242, 38], [4, 2], [17, 6], [1, 1]],
    ]
    print("18 only and both clocks, cases and correct prices", table)
    print("First disagreements", rivals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    native()
    survey()
