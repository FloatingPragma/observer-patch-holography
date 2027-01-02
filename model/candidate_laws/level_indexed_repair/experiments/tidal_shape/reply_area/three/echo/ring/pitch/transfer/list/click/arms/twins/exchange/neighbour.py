"""Switch 38's registered neighbour on copies of the paid phase experiment."""

from pathlib import Path
from runpy import run_path
from hashlib import sha256
from gzip import decompress
import json
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "eight.py"))
Q, S, U = G["Q"], G["S"], G["U"]
OUT = HERE / "neighbour.json.gz"
NEW = (2, 6, 7, 11, 10, 14)
DIGEST = "0b0a4637caec97cedfd98050216aa54e94bf93246344067e0a7abcd729669546"


def acquire(cases=None):
    A = run_path(str(HERE / "acquire.py"))["A"]
    settings = {
        (p, h): A["R"]["SWAP"](A["R"]["A"]["apparatus"](p), *pair)
        for p in (False, True)
        for h, pair in ((19, (40, 19)), (21, (38, 21)), (23, (38, 23)))
    }
    menu, _ = S["F"]["read"]("fresh")
    opts = menu[Q["CASE"]][-1]
    _, _, ways = S["setting"](opts)
    fund = A["FUND"]

    def one(row, h, rev):
        pr, s, a, c, n = row[:5]
        log = []
        app, idx = settings[pr, h]
        if h != 19:
            assert idx[38] == 0 and idx[h] == app.bea
        bank = S["prepare"](A, app, idx, opts, ways.index(3 if a else 10), True, rev)
        x, y = int(idx[19]), int(idx[40])
        r = A["N"]["reserve"](
            bank,
            {
                x: 600,
                y: 600,
                int(idx[10]): 4,
                int(idx[3]): 4,
                int(idx[8]): int(bool(n)),
            },
        )
        offset = (19 - int(r.progress[0])) % 2
        fund(r, {x: 600}, limit=1 + offset, reverse=rev)
        assert r.debit[x] == 3 and r.debit[y] == 0
        pay = {y: 600}

        previous = {}
        pulse = None if n else 0
        for i in range(2, 321):
            fund(r, pay, limit=1, reverse=rev)
            pay = {}
            for u in (10, 3):
                p = int(idx[u])
                target = 30 if u not in previous else 66
                if previous.get(u) != 0 and r.credit[p] >= target + 3 * s:
                    w = r.words(p).tobytes()
                    pay[p] = Q["spend"](w, u, c, previous.get(u))
                    log.append([u, len(w), pay[p]])
                    previous[u] = 0 if u in previous else pay[p]
            v = int(idx[8])
            if pulse is None:
                base = Q["signal"](r.words(v).tobytes())
                if base is not None:
                    pulse = base + (n - 63)
            if pulse and r.credit[v] >= pulse:
                log.append([8, len(r.words(v)), 1])
                pay[v] = 1
                pulse = 0
            if pulse == 0 and previous == {10: 0, 3: 0}:
                break
        assert i < 320
        fund(r, pay, limit=320 - i, reverse=rev)
        assert not r.remaining
        raw = [r.words(int(idx[u])).tobytes().hex() for u in U]
        if len(row) > 5:
            assert row[5:7] == [log, raw]
        assert all(r.funding_log[int(idx[u]), j] == (g,) for u, j, g in log)
        pages = list(r.journal(int(idx[38])))
        assert not any("grantsSincePrevious" in e for e in pages)
        assert len(pages) == 1 + len(bytes.fromhex(raw[3]))
        return (
            log,
            raw,
            [
                [e["latestForeignCredit"] for e in pages if "latestForeignCredit" in e],
                sha256(
                    json.dumps(pages, sort_keys=True, separators=(",", ":")).encode()
                ).hexdigest(),
            ],
        )

    from itertools import product

    old = Q["records"]()
    if cases is None:
        cases = [k for k in old if k[-1] in (131, 132)] + list(
            product((False, True), NEW, (0, 1), (0, 1), (131, 132))
        )
    for k in cases:
        row = old.get(k, k)
        results = []
        expected = None
        for h in (19, 21, 23):
            data = one(row, h, False)
            assert data == one(row, h, True)
            log, raw, reading = data
            if not results:
                expected = log, raw
            assert (log, raw) == expected
            results.append(reading)
        yield [*k, *results, [] if k in old else [log, raw]]


def records():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    assert len(rows) == 208
    if "--native" in sys.argv:
        assert list(acquire()) == rows
    old = Q["records"]()
    result = {}
    for r in rows:
        k = tuple(r[:5])
        assert (k[1] in NEW) == bool(r[8])
        log, raw = r[8] or old[k][5:7]
        assert all(u != 38 for u, _, _ in log)
        assert k not in result
        result[k] = tuple(map(bytes.fromhex, raw)), r[5:8]
    return result


def counts(priority, books):
    # Relay 23 counts 40's incoming tickets strictly before each issue to 38.
    assert U[3:5] == (38, 23) and U[7] == 40
    paid = G["ROUTES"](priority, books)
    slot = 3 + S["P"]["slots"](priority)[23].index(40)
    assert books[7].count(2) == books[4].count(slot) == 160
    return {j + 1: books[4][:i].count(slot) for j, v, i in paid[3] if v == 4}


def excesses(reports):
    return [
        (j, v - 2 * j) for j, v in enumerate(reports, 1) if j % 3 == 0 and v > 2 * j
    ]


def forecast(m):
    offset = 4 * (m // 3 - 10)
    return {
        2 * m + j: k + offset
        for j, k in zip((57, 69, 77, 81, 89), (78, 86, 90, 92, 98), strict=True)
    }


def adjust(priority, books, d):
    """Test a different rule when just the probe threshold changes."""
    times = G["local"](priority, 19, books, d)
    turns = S["turns"](books[0])
    for i, j in enumerate(G["positions"](books[0], 3)):
        if i >= 2 and turns[i] == turns[i - 2] + 2:
            times[0][j] += 8
    # At 8 count incoming payments from 19. Check only preceding entries.
    w = books[1]
    count = 0
    triple = None
    returns = []
    for j, c in enumerate(w):
        if c == 4:
            count += 1
        if c == 0:
            if len(returns) >= 2 and count == returns[-2] + 2:
                times[1][j] += 8
            returns.append(count)
            if j >= 2 and w[j - 2 : j + 1] == bytes((1, 2, 0)):
                triple = count
        if c in (1, 2) and triple == count - 1:
            times[1][j] += 8
    assert tuple(returns) == tuple(turns)
    for v in (0, 1):
        assert all(x < y for x, y in zip(times[v], times[v][1:]))
    return times


def probe_pair(p, first, second):
    assert first[2:] == second[2:]

    # Dropping the edge 19↔8 leaves timed anchors on eight's other two links.
    def external(books, times):
        return [
            (c, t) for c, t in zip(books[1], times[1], strict=True) if c not in (0, 4)
        ]

    copies = []
    for books in (first, second):
        clocks = [adjust(p, books, d) for d in (1, 2)]
        assert G["extend"](books, G["ROUTES"](p, books), *clocks)
        copies.append([external(books, t) for t in clocks])
    assert copies[0] == copies[1]


def at_21(panel):
    # The original dates conflict on two matched contacts of the same worker.
    result = []
    for n in (131, 132):
        books = panel[False, 0, 0, 0, n][0]
        paid = G["ROUTES"](False, books)
        j = next(j for j, u, i in paid[1] if (u, i) == (2, 130))
        i = next(i for j, u, i in paid[2] if (j, u) == (132, 1))
        result.append(
            [
                G["local"](False, 19, books, d)[1][i]
                + 2 * d
                - G["local"](False, 19, books, d)[1][j]
                for d in (1, 2)
            ]
        )
    assert result == [[5, 7], [13, 15]]


def check():
    panel = records()
    assert len({marks[0][1] for _, marks in panel.values()}) == 1
    assert len({marks[1][1] for _, marks in panel.values()}) == 1
    at_21(panel)
    paired = 0
    for k, (books, marks) in panel.items():
        p, s, a, c, n = k
        if n == 131:
            probe_pair(p, books, panel[p, s, a, c, 132][0])
        w = books[3]
        assert len(w) == 242 and w[6:] == w[:-6]
        assert marks[0][0] == []
        assert all(len(reports) == 121 for reports, _ in marks[1:])
        extra = excesses(marks[2][0])
        m = extra[0][0]
        assert extra == [(m, 1), (m + 36, 1)] and m == 30 + 3 * s
        seen = counts(p, books)
        assert all(seen[j] == v for j, v in forecast(m).items())
        assert seen[3] == 2
        # Full cycles at 38, with 40's turn error bounded by 1/1000.
        b = 21 + s
        assert (129 + 6 * s - 3, 141 - 129) == (6 * b, 12)
        assert (seen[129 + 6 * s], seen[141 + 6 * s]) == (2 + 4 * b, 8 + 4 * b)
        assert 999 * 2 * (4 * b - 1) - 1001 * 7 * b > 810 * (b + 2)
        later = (p, s + 4, a, c, n)
        if later not in panel or (s in NEW) != (s + 4 in NEW):
            continue
        other, nextmarks = panel[later]
        assert other[3] == w and marks[:2] == nextmarks[:2]
        r, t = marks[2][0], nextmarks[2][0]
        assert r[: m - 1] == t[: m - 1] and r[m - 1] == t[m - 1] + 1
        assert (r[m + 35], t[m + 35]) == (2 * (m + 36) + 1, 2 * (m + 36))
        for ns, b in ((seen, 92), (counts(p, other), 94)):
            assert [ns[2 * m + j] - 4 * s for j in (71, 81, 101)] == [87, b, 106]
        paired += 1
    assert paired == 128
    blanks = 0
    for k, r in Q["records"]().items():
        p, s, _, _, n = k
        if n != 0:
            continue
        w = tuple(map(bytes.fromhex, r[6]))
        ns = counts(p, w)
        assert [ns[j + 6 * s] - 4 * s for j in (117, 129, 137, 141, 149)] == [
            78,
            86,
            90,
            93,
            98,
        ]
        blanks += 1
    assert blanks == 56
    print(
        len(panel),
        "active trials,",
        paired,
        "paired comparisons,",
        blanks,
        "unfunded controls",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
