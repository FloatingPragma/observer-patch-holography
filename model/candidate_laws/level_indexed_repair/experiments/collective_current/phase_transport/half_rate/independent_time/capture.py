"""Measure three restored buyers after an undriven launch."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "turn_pair.py"))
P = T["P"]
CASES = T["CASES"] + T["OTHER"]
FILE = HERE / "capture.json.gz"
DIGEST = "91ea389f8cf1d8dd523b89828445dcea7526c93e23ed41a4ed4b254df80e47ed"

COMPLETE = "b3e889a821a756ba977f3d1e71785f3cb914a5e4c90ab202fbab3821bdb43f5b"


def layout(level, priority):
    chart, at = P["layout"](level, priority == 1)
    u, c, x, h, v, y, d, p, s, outer_x, outer_d = [
        at[k]
        for k in (2034, 2039, 2036, 1995, 1998, 1993, 2032, 2045, 1941, 2043, 1937)
    ]
    if priority == 2:
        chart = chart.copy()
        for buyer, last in ((x, outer_x), (d, outer_d)):
            out, inc = chart[buyer]
            chart[buyer] = (out, tuple(t for t in inc if t != last) + (last,))
    return chart, (u, c, x, h, v, y, d, p, s, outer_x, outer_d)


def terminal(chart, roles, books, k):
    u, c, x, h, v, y, d = roles[:7]
    region = set(roles[:7])
    target = {}
    for w in roles[:7]:
        first = next(r for r in books[w] if r < 3)
        q = 3 * k + 12
        while True:
            dest = chart[w][0][(first + q - 1) % 3]
            if dest not in region or (w == c and dest == u):
                break
            q += 1
            assert q <= 3 * k + 14
        target[w] = q + 3 * (w == c)
    return target


def closure(chart, roles, pages, k):
    target = terminal(chart, roles, pages, k)
    money = dict(zip(roles[:7], (6, 3, 4, 7, 1, 7, 1), strict=True))
    need = {w: limit - sum(z < 3 for z in pages[w]) for w, limit in target.items()}
    return money, need


def acquire(close=False, late=False, continuation=None):
    from copy import deepcopy
    from dataclasses import replace
    import ctypes
    import numpy as np

    R = run_path(str(HERE / "passive_run.py"))
    pay = R["LAB"]["PAY"]
    kernel = R["LAB"]["PRICE"]["K"]
    amounts, doors = R["openings"]()[3]

    def admit(b, i):
        req = np.array([-i - 1, 1], dtype=np.int32)
        view = kernel["View"](*(getattr(b, k).ctypes.data for k in kernel["FIELDS"]))
        assert (
            kernel["native"]().mounted(
                ctypes.byref(view),
                b.a.sink,
                b.a.bea,
                b.front.shape[1],
                req.ctypes.data,
                2,
            )
            == 0
        )

    rows = []
    for level, rev in T["PANELS"]:
        if late and level == 5:
            continue
        base, nodes, ring, shifts, _ = R["prepare"](level, rev)
        if type(late) is int:
            sp = R["LAB"]["LAB"]["SP"]
            stripe = list(R["LAB"]["DESIGN"]["designs"](6))[2]
            base, coord, size = sp["PROBE"]["prepare"](
                sp["ACQ"]["TEMPLATE"],
                (level, 0, True, 0),
                rev,
                changes=(),
                hands=tuple(tuple(a for a, _ in lane) for lane in stripe),
                counts=tuple(n for _, n in stripe[0]),
                wide=late > 25,
                radius_limit=late,
            )
            assert size == late
            for q, z in R["LAYOUT"](level)[4].items():
                if z in coord:
                    assert nodes[q] == coord[z]
        local = [(k + j) % 3 for k, j in zip(doors, shifts, strict=True)]
        start = R["FULL"]["launch"](base, nodes, ring, amounts, local)
        for priority in range(2 if late else 3):
            chart, roles = layout(level, priority)
            u, c, x, h, v, y, d, p, s, ox, od = roles
            table = start.a.priority.copy()
            if priority == 1:
                table = table[:, ::-1].copy()
            if priority == 2:
                for buyer in (x, d):
                    table[nodes[buyer]] = [nodes[w] for w in chart[buyer][1]]

            def pages(b):
                return [b.words(nodes[w]).tobytes().hex() for w in roles]

            def sale(before, k, extend):
                b = deepcopy(before)
                log = []

                def ask(w):
                    a = nodes[w]
                    t = pay(b, a)
                    extra = t is None
                    if extra:
                        admit(b, a)
                        t = pay(b, a)
                    assert t
                    log.append([extra, list(map(int, t))])

                for w in (x, d, d):
                    ask(w)
                while b.debit[nodes[c]] < 3 * k + 1:
                    ask(c)
                for w in (x, x, d):
                    ask(w)
                for w in (c, x, d):
                    assert pay(b, nodes[w]) is None

                if extend == "all":
                    cutwords = {w: b.words(nodes[w]).tobytes() for w in roles}
                    extra, need = closure(chart, roles, cutwords, k)
                    for granted, t in log:
                        extra[t[0]] -= int(granted)
                    for w, n in extra.items():
                        assert n >= 0
                        for _ in range(n):
                            admit(b, nodes[w])
                    while any(need.values()):
                        progress = False
                        for w, left in tuple(need.items()):
                            if not left:
                                continue
                            t = pay(b, nodes[w])
                            if t:
                                log.append([False, list(map(int, t))])
                                need[w] -= 1
                                progress = True
                        assert progress
                    for w in need:
                        assert pay(b, nodes[w]) is None
                    return [extra[w] for w in roles[:7]], log, pages(b)
                if extend:
                    for w in (u, v):
                        for _ in range(3):
                            ask(w)
                return log, pages(b)

            for plan in ("-", "5", "6", "45", "56") if late else CASES:
                emitted = []
                bank = type(start)(
                    replace(start.a, sources=[], mask=0 * start.a.mask, priority=table)
                )
                for letter in plan:
                    if not letter.isdigit():
                        continue
                    while bank.credit[nodes[x]] < 3 * int(letter):
                        assert not bank.settled
                        bank.advance(limit=1, reverse=rev)
                    assert bank.credit[nodes[x]] == 3 * int(letter)
                    tickets = []
                    for q in (x,) if "a" in plan else (x, h):
                        t = pay(bank, nodes[q])
                        tickets.append(list(map(int, t)) if t else None)
                    emitted.append(tickets)
                if continuation is not None:
                    assert late and not close
                    result = continuation(bank, nodes, chart, roles, rev, sale, pages)
                    rows.append([level, rev, priority, plan, result, emitted])
                    continue
                trials = []
                for k in range(9, 13) if late else range(5, 10 if level == 202 else 7):
                    code = 3 + chart[u][1].index(p)
                    while bank.words(nodes[u]).tobytes().count(code) < k:
                        assert not bank.settled
                        bank.advance(limit=1, reverse=rev)
                    trials.append(
                        [
                            k,
                            [len(bank.words(nodes[w])) for w in roles],
                            *(
                                [sale(bank, k, "all")]
                                if close
                                else [sale(bank, k, False), sale(bank, k, True)]
                            ),
                        ]
                    )
                bank.advance(reverse=rev)
                assert bank.settled
                rows.append(
                    [level, rev, priority, plan, trials, pages(bank)]
                    + ([emitted] if late else [])
                )
            print(level, rev, priority, len(rows), flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


def read(path, digest, close=False):
    data = decompress(path.read_bytes())
    assert sha256(data).hexdigest() == digest
    if "--native" in sys.argv:
        assert acquire(close) == data
    rows = json.loads(data)
    assert [r[:4] for r in rows] == [
        [level, rev, p, q]
        for level, rev in T["PANELS"]
        for p in range(3)
        for q in CASES
    ]
    return rows


def issues(page):
    return sum(z < 3 for z in page)


def check_sale(chart, roles, start, sale, extra=(), base_count=None):
    """Rebuild refusal, grant, new doors and signed contacts from the books."""
    log, pages = sale
    page = start.copy()
    money = Counter()
    available = dict(zip(roles[:7], (1, 0, 0, 0, 3, 0, 2), strict=True))
    for w in available:
        available[w] += len(page[w]) - 2 * issues(page[w])
        assert available[w] >= 0
    for i, (fresh, ticket) in enumerate(log):
        if i == base_count:
            for w, n in zip(roles[:7], extra, strict=True):
                assert n >= 0
                money[w] += n
                available[w] += n
        a, b, j, f, n, m = ticket
        assert n == issues(page[a]) + 1
        assert j == (next(z for z in page[a] if z < 3) + n - 1) % 3
        assert chart[a][0][j] == b and 3 <= f < 6 and chart[b][1][f - 3] == a
        assert fresh == (available[a] == 0)
        if fresh:
            available[a] += 1
            money[a] += 1
        available[a] -= 1
        if b in page:
            assert m == len(page[b]) - issues(page[b]) + 1
            assert page[a].count(j) == page[b].count(f)
            page[b] += bytes([f])
        if b in available:
            available[b] += 1
        page[a] += bytes([j])
    assert [page[w].hex() for w in roles] == pages
    return money, available, page


def marker(w, prev):
    return next(
        (i for i, q in enumerate(w, 1) if q == 5 and issues(w[:i]) == prev), None
    )


def verify():
    data = read(FILE, DIGEST)
    full = read(HERE / "capture_all.json.gz", COMPLETE, True)
    old = T["archive"](2) | T["archive"](3)
    tables = {(lev, m): layout(lev, m) for lev in (5, 202) for m in range(3)}
    same = {}
    results = Counter()
    for row, whole in zip(data, full, strict=True):
        lev, rev, priority, plan, trials, words = row
        assert whole[:4] == row[:4] and whole[5] == words
        chart, roles = tables[lev, priority]
        u, c, x, h, v, y, d, p, s, ox, od = roles
        pages = {w: bytes.fromhex(line) for w, line in zip(roles, words, strict=True)}
        ref = old[lev, rev, priority == 1, plan][2]
        for w in roles:
            original = bytes.fromhex(ref[str(w)])
            if priority == 2 and w in (x, d):
                original = bytes(
                    q
                    if q < 3
                    else 3 + chart[w][1].index(tables[lev, 0][0][w][1][q - 3])
                    for q in original
                )
                assert [q for q in pages[w] if q < 3] == [q for q in original if q < 3]
                assert Counter(pages[w]) == Counter(original)
            else:
                assert pages[w] == original
        assert [t[0] for t in trials] == list(range(5, 10 if lev == 202 else 7))
        for (k, pos, primary, extended), (kk, lengths, closing) in zip(
            trials, whole[4], strict=True
        ):
            assert k == kk and pos == lengths
            start = {w: pages[w][:j] for w, j in zip(roles, pos, strict=True)}
            assert start[u].count(3 + chart[u][1].index(p)) == k
            assert issues(start[x]) == 3 * k - 3 and issues(start[d]) == 3 * k - 1
            if priority == 2:
                assert marker(start[x], 3 * k - 3) == len(start[x])
                assert marker(start[d], 3 * k - 1) == len(start[d])
                results["local"] += 1
            log = primary[0]
            assert [t[0] for _, t in log] == [x, d, d] + [c] * (
                3 * k + 1 - issues(start[c])
            ) + [x, x, d]
            price, held, post = check_sale(chart, roles, start, primary)
            assert not any(held[w] for w in (x, d, c))
            assert [issues(post[w]) for w in (x, d, c)] == [3 * k, 3 * k + 2, 3 * k + 1]
            assert log[-4][1][:2] == [c, u]
            assert log[-4][1][4:] == [3 * k + 1, 3 * k]

            def match(label, value):
                assert same.setdefault((lev, rev, priority, k, label), value) == value

            match("payer", start[p])
            match(
                "destination",
                tuple(
                    (a, b, j, n) for _, (a, b, j, _, n, _) in log if b not in (c, x, d)
                ),
            )
            match(
                "issues", tuple(bytes(q for q in post[w] if q < 3) for w in (x, d, c))
            )
            assert price[x] == 0 and price[c] <= 1 and price[d] <= 1
            signal = {"-": (), "3a": (), "4a": (), "13": (1,), "24": (2,)}.get(plan)
            if signal is None:
                signal = tuple(map(int, plan))
            a = sum(j % 2 == k % 2 for j in signal)
            b = len(signal) - a
            assert (price[c], price[d]) == (1 - a, 1 - b)
            assert (
                extended[0][: len(log)] == log
                and [t[0] for _, t in extended[0][len(log) :]] == [u] * 3 + [v] * 3
            )
            grants, _, _ = check_sale(chart, roles, start, extended)
            assert grants.total() == 4
            assert (grants[u], grants[v]) == (a, 2 + b)
            extra, more, end = closing
            assert more[: len(log)] == log
            paid, free, final = check_sale(
                chart, roles, start, (more, end), extra, len(log)
            )
            assert paid.total() == 29 and sum(extra) == 29 - price.total()
            assert all(not m for m in free.values())
            target = terminal(chart, roles, start, k)
            assert all(issues(final[w]) == n for w, n in target.items())
            match("grants", tuple(paid[w] for w in target))
            match("final", tuple(bytes(q for q in final[w] if q < 3) for w in target))
            results[price.total()] += 1
    assert results == {0: 108, 1: 216, 2: 108, "local": 144}
    print("Three buyers", results, "Whole circuit 29 in all 432 continuations.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
