"""Weigh a settled payment and release the surrounding circuit without a trigger."""

from collections import Counter
from dataclasses import replace
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "capture.py"))
FILE = HERE / "caught_signal.json.gz"
CASES = (1, 12, 54, 71, 84, 3)


def apparatus(lev, pr):
    chart, roles = M["layout"](lev, pr)
    u, c, x, h, v, y, d, p, s, *_ = roles
    (g,) = set(chart[y][0]) - {v, d}
    target, j, k = chart[g][0]
    assert target == y
    return chart, tuple(
        dict.fromkeys((*roles, g, j, k, *chart[p][0], *chart[s][0], *chart[v][0]))
    )


PAIRS = ("-", "2", "3", "4", "5", "24", "25", "34", "35")


def offers(b, nodes, roles, rev, plan, pay):
    x, h = roles[2:4]
    result = []
    for digit in plan.strip("-"):
        target = 3 * int(digit)
        while b.credit[nodes[x]] < target:
            assert not b.settled
            b.advance(limit=1, reverse=rev)
        assert b.credit[nodes[x]] == target
        tickets = []
        for w in (x, h):
            t = pay(b, nodes[w])
            tickets.append(None if t is None else list(map(int, t)))
        result.append([target, tickets])
    b.advance(reverse=rev)
    assert b.settled
    return result


def acquire(pulses=False, *, cases=CASES):
    import numpy as np

    run = run_path(str(HERE / "passive_run.py"))
    from continuation import reserve, advance_reserved

    out = []
    for lev, rev in ((202, False), (202, True), (5, False)):
        base, nodes, units, shifts, _ = run["prepare"](lev, rev)
        for pr in (0, 1):
            chart, roles = apparatus(lev, pr)
            u, c, x, h, v, y, d, p, s, ox, od, g, j, k, *_ = roles
            iy, ig = nodes[y], nodes[g]

            def pages(b):
                return [b.words(nodes[w]).tobytes().hex() for w in roles]

            def difference(b, old):
                return (
                    b.stock.copy(),
                    b.hand.copy(),
                    b.sent - old[0],
                    b.credit - old[1],
                    b.debit - old[2],
                )

            for case in (3,) if pulses else cases:
                amounts, doors = run["openings"]()[case]
                hot = run["FULL"]["launch"](
                    base,
                    nodes,
                    units,
                    amounts,
                    [(a + b) % 3 for a, b in zip(doors, shifts, strict=True)],
                )
                hand = hot.a.hand
                assert hand[ig] == 1
                stock = hot.a.stock
                assert [int(stock[nodes[w]]) for w in (g, y, j, k)] == [2, 1, 1, 1]
                cold = np.minimum(stock, 1)
                cold[[nodes[w] for w in (y, j, k)]] = 0
                assert cold[ig] == 1 and not stock[hot.a.sink]
                release = {i: int(q - 1) for i, q in enumerate(stock) if q > 1}
                priority = (
                    hot.a.priority[:, ::-1].copy() if pr else hot.a.priority.copy()
                )
                init = type(hot)(
                    replace(
                        hot.a,
                        stock=cold,
                        mask=0 * hot.a.mask,
                        sources=[],
                        priority=priority,
                    )
                )
                arms = []
                for occupied in (False, True):
                    prep = {ig: 3} if occupied else {nodes[j]: 1, nodes[k]: 1}
                    b = reserve(init, prep)
                    advance_reserved(b, prep, reverse=rev)
                    assert b.settled
                    desired = np.minimum(stock, 1)
                    desired[iy] = int(occupied)
                    assert np.array_equal(b.stock, desired) and np.array_equal(
                        b.hand, hand
                    )
                    assert b.debit.sum() == b.credit.sum() == 3 * int(occupied)
                    before = pages(b)
                    initial = (b.sent.copy(), b.credit.copy(), b.debit.copy())
                    # Interrogate a copy at rest. Stop on the very first issue.
                    probe = reserve(b, {iy: 2})
                    for price in (1, 2):
                        advance_reserved(probe, {iy: 1}, limit=0)
                        while not probe.settled and not probe.debit[iy]:
                            probe.advance(limit=1, reverse=rev)
                        if probe.debit[iy]:
                            break
                        assert probe.settled and probe.debit.sum() == b.debit.sum()
                    assert probe.debit[iy] == 1
                    assert probe.debit.sum() == b.debit.sum() + 1
                    if not occupied:
                        witness = difference(probe, initial)
                    else:
                        assert all(
                            np.array_equal(a, t)
                            for a, t in zip(
                                witness, difference(probe, initial), strict=True
                            )
                        )
                    test = pages(probe)
                    if pulses:
                        comparisons = []
                        for plan in PAIRS:
                            free = reserve(b, release)
                            advance_reserved(free, release, limit=0)
                            pair = offers(
                                free, nodes, roles, rev, plan, run["LAB"]["PAY"]
                            )
                            if plan == "-":
                                goal = difference(free, initial)
                            else:
                                assert all(
                                    np.array_equal(a, t)
                                    for a, t in zip(
                                        goal, difference(free, initial), strict=True
                                    )
                                )
                            comparisons.append([plan, pair, pages(free)])
                            print(lev, rev, pr, occupied, plan, flush=True)
                        arms.append([before, price, test, comparisons])
                        continue
                    free = reserve(b, release)
                    advance_reserved(free, release, reverse=rev)
                    assert free.settled and not free.remaining
                    end = pages(free)
                    losses = int(free.stock[-1])
                    if not occupied:
                        late = reserve(free, {iy: 1})
                        advance_reserved(late, {iy: 1}, reverse=rev)
                        assert late.settled
                        restored = difference(late, initial)
                        more = pages(late)
                    else:
                        assert all(
                            np.array_equal(a, t)
                            for a, t in zip(
                                restored, difference(free, initial), strict=True
                            )
                        )
                        more = None
                    arms.append([before, price, test, end, losses, more])
                out.append([lev, rev, pr, case, arms])
                print(lev, rev, pr, case, len(out), flush=True)
    return json.dumps(out, separators=(",", ":")).encode()


SECOND = "dc6b646c9dd67211a5be1546221bffabb6094b295945b81d50c7df181b5b3afa"
PRIMARY = "202ffeef23d26096f710d8ba56025aaaa46c22ea38862ca8672f8d20ca7e3bb6"
P = M["P"]
OUTER = run_path(str(HERE / "outer_payers.py"))
issues = M["issues"]


def pages(roles, values):
    return dict(zip(roles, map(bytes.fromhex, values), strict=True))


def after(roles, before, values):
    books = pages(roles, values)
    assert all(book.startswith(before[w]) for w, book in books.items())
    return {w: book[len(before[w]) :] for w, book in books.items()}


def arrivals(chart, a, b):
    return 3 + chart[b][1].index(a)


def check_books(chart, books):
    for a, book in books.items():
        assert all(op < 6 for op in book)
        for slot, b in enumerate(chart[a][0]):
            if b in books:
                assert book.count(slot) == books[b].count(arrivals(chart, a, b))


def marks(chart, roles, q, n):
    u, c, _, _, _, _, _, p, s = roles[:9]
    letters = []
    for incoming, group in groupby(q[u], lambda z: z >= 3):
        if incoming:
            names = [chart[u][1][x - 3] for x in group]
            letters.extend((w, str(int(c in names))) for w in names if w in (p, s))
    assert [w for w, _ in letters[: 2 * n]] == [p, s] * n
    positions = [i for i, z in enumerate(q[u]) if z == arrivals(chart, p, u)]
    jobs = "".join(str(issues(q[u][i:j])) for i, j in zip(positions, positions[1:]))
    return "".join(c for w, c in letters[: 2 * n]), jobs


def clock(chart, roles, q, n):
    u, c, _, _, _, _, _, p, s = roles[:9]
    ticks = []
    for a in (p, s):
        book = q[a]
        slots = [i for i, j in enumerate(book) if j == chart[a][0].index(u)]
        ticks.append(book[: 1 + slots[n - 1]])
    return ticks


def archive(pair):
    file = HERE / "caught_pairs.json.gz" if pair else FILE
    raw = decompress(file.read_bytes())
    assert sha256(raw).hexdigest() == (SECOND if pair else PRIMARY)
    if "--native" in sys.argv:
        assert acquire(pulses=pair) == raw
    rows = json.loads(raw)
    assert [r[:4] for r in rows] == [
        [lev, rev, pr, case]
        for lev, rev in ((202, False), (202, True), (5, False))
        for pr in (0, 1)
        for case in ((3,) if pair else CASES)
    ]
    return rows


def first():
    previous = P["load"]()
    stats = Counter()
    comparison = {}
    for lev, rev, pr, case, arms in archive(False):
        mount = lev, rev, pr
        chart, roles = panel(lev, pr)
        at = address(lev, pr)[1]
        u, c, x, h, v, y, d, p, s, ox, od, g, j, k, *_ = roles
        n = 9 if lev == 202 else 6
        ordinary = next(
            row
            for i, row in enumerate(P["trials"](previous[f"{lev}/{int(rev)}/{pr}"]))
            if i == case
        )
        assert len(arms) == 2
        for occupied, (pre, bid, probe, final, lost, more) in enumerate(arms):
            before = pages(roles, pre)
            assert sum(map(len, before.values())) == 6 * occupied
            check_books(chart, before)
            assert before[g] == bytes((1, 2, 0)) * occupied
            assert before[y] == bytes([arrivals(chart, g, y)]) * occupied
            test = after(roles, before, probe)
            check_books(chart, test)
            assert bid == 2 - occupied and len(test[y]) == 1 and issues(test[y]) == 1
            assert sum(map(len, test.values())) == 2
            q = after(roles, before, final)
            check_books(chart, q)
            pattern, jobs = marks(chart, roles, q, n)
            ticks = clock(chart, roles, q, n)
            paths = OUTER["traces"](chart, at, q)
            through = 14 if lev == 202 else 8
            keys = [OUTER["CLK"]["key"](paths[m], 2) for m in range(2, through + 1)]
            assert all(a == keys[0] for a in keys)
            if lev == 202:
                assert OUTER["check"](chart, at, q, paths, 14) == jobs[4:14]
            if not occupied:
                blank = q
                task = test
                count = lost
                recovered = after(roles, before, more)
                check_books(chart, recovered)
                assert all(recovered[w].startswith(q[w]) for w in roles)
                h0 = ticks
                old = paths
            else:
                assert more is None
                assert task == test and lost == count + 1
                assert ticks == h0
                assert all(paths[m] == old[m] for m in range(2, through + 1))
                assert q == {w: ordinary[w].translate(P["STRIP"]) for w in roles}
                assert all(Counter(recovered[w]) == Counter(q[w]) for w in roles)
                for w in roles:
                    assert bytes(i for i in recovered[w] if i < 3) == bytes(
                        i for i in q[w] if i < 3
                    )
                assert issues(q[y]) - issues(blank[y]) == (
                    2 if lev == 5 else 4 if rev else 5
                )
                assert issues(q[u]) - issues(blank[u]) == (
                    3 if lev == 202 and not rev else 0
                )
                assert blank[y].count(chart[y][0].index(g)) < q[y].count(
                    chart[y][0].index(g)
                )
            group = 0 if not occupied or case == 3 else 1 if case in (1, 12) else 2
            cycle = ("1010", "1100", "0011")[group]
            assert pattern[4:] == (cycle * n)[: 2 * n - 4]
            assert jobs[2:n] == (("33", "42", "24")[group] * n)[: n - 2]
            if lev == 202:
                assert jobs[4:14] == ("3333333333", "4242424233", "2424242333")[group]
            stats[lev, occupied, group] += 1
        if case == 3:
            comparison[mount] = arms
    print("Weighed captures", stats)
    return comparison


panel = cache(apparatus)
address = cache(P["layout"])


def action(chart, book, ticket):
    a, b, j, slot, n, m = ticket
    assert chart[a][0][j] == b and arrivals(chart, a, b) == slot
    i = [k for k, t in enumerate(book[a]) if t < 3][n - 1]
    r = [k for k, t in enumerate(book[b]) if t >= 3][m - 1]
    assert book[a][i] == j and book[b][r] == slot
    assert book[a].count(j, 0, i + 1) == book[b].count(slot, 0, r + 1)
    return i, r


def pairs(plain):
    seen = Counter()
    for lev, rev, pr, case, arms in archive(True):
        chart, roles = panel(lev, pr)
        u, c, x, h, v, y, d, p, s, ox, od, g, j, k, *_ = roles
        reference = plain[lev, rev, pr]
        for occ, (pre, bid, probe, plans) in enumerate(arms):
            assert [pre, bid, probe] == reference[occ][:3]
            before = pages(roles, pre)
            assert [plan for plan, *_ in plans] == list(PAIRS)
            for plan, acts, books in plans:
                q = after(roles, before, books)
                check_books(chart, q)
                if plan == "-":
                    assert books == reference[occ][3]
                    passive = q
                    if not occ:
                        ticks = clock(chart, roles, q, 10 if lev == 202 else 8)
                assert clock(chart, roles, q, 10 if lev == 202 else 8) == ticks
                assert all(Counter(q[w]) == Counter(passive[w]) for w in roles)
                assert [i for i, _ in acts] == [3 * int(i) for i in plan.strip("-")]
                for i, (trigger, (a, b)) in enumerate(acts):
                    start, end = action(chart, q, a)
                    assert a[0] == x and start + 1 - a[4] == trigger
                    if b is not None:
                        j0, _ = action(chart, q, b)
                        assert a[1] == b[0] == h and b[1] == v and j0 == end + 1
                    if i == 0 and trigger == 6:
                        assert a[:2] == [x, h] and a[4:] == [6, 6]
                        assert b[4:] == [6, 5 + 2 * occ]
                    if not occ and trigger != 6:
                        assert a[1] == ox and b is None
                    if occ:
                        success = not i or plan in ("25", "34")
                        assert (b is not None) == success
                        assert a[1] == (h if success else c)
                bits, jobs = marks(chart, roles, q, 10)
                phase = (
                    0
                    if not occ or plan == "-"
                    else 3
                    if plan in ("25", "34")
                    else 1
                    if plan[0] in "24"
                    else 2
                )
                if lev == 202:
                    assert (
                        bits[10:] == (("1010", "0011", "1100", "0101")[phase] * 3)[:10]
                    )
                    assert jobs[5:11] == ("33", "24", "42", "33")[phase] * 3
                else:
                    assert jobs[5:9] == ("3333", "2333", "4233", "3233")[phase]
                seen[lev, occ, phase] += 1
    assert sum(seen.values()) == 108
    print("Phase trials", seen)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    pairs(first())
