"""Try one two-payment instruction at different local receipts, then release."""

from collections import Counter
from dataclasses import replace
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "passive.py"))
FILE = HERE / "turn_pair.json.gz"
DIGEST = "e12af182182042e11577af9743d2f8293409acb34f4efa9527f15b7f315dda5b"
LATER = HERE / "turn_later.json.gz"
SECOND = "c36ece2e196e02f3e205724d8c0584edd30e5489d38dd33d3b3842bb81d230de"
BOTH = HERE / "turn_both.json.gz"
FURTHER = "debc6d6062c6ad0e95f1661201251296528b45069014fa24135ccc8d295870fa"
SHIFT = HERE / "turn_shift.json.gz"
FINAL = "8179dc919d706beedddbb6f5b5bd5fd1a7fdbd83c7eb7d4de3b08eaf72bb5d04"
OTHER = ("1", "2", "12", "23", "13", "24")
CASES = ("-", "3", "4", "3a", "4a", "34")
PANELS = ((5, False), (202, False), (202, True))


def acquire(later=False, extra=()):
    ex = run_path(str(HERE / "passive_run.py"))
    lab = ex["LAB"]
    amounts, doors = ex["openings"]()[3]
    rows = []
    for level, reverse in PANELS:
        base, nodes, units, shifts, tags = ex["prepare"](level, reverse)
        local = [(k + j) % 3 for k, j in zip(doors, shifts, strict=True)]
        first = ex["FULL"]["launch"](base, nodes, units, amounts, local)
        mask = first.a.mask.copy()
        mask.fill(0)
        for flip in (False, True):
            chart, at = P["layout"](level, flip)
            u, b, h = (units[i] for i in (0, 2, 3))
            p, s = at[2045], at[1941]
            rim = set(units) | {t for r in units for t in chart[r][0]}
            if later >= 2:
                rim.add(at[1942])
            rim.update(at[i] for i in extra)
            look = (u, p, s, b, h)
            priority = first.a.priority.copy()
            if flip:
                priority = priority[:, ::-1].copy()
            for plan in OTHER if later == 3 else CASES:
                bank = type(first)(
                    replace(
                        first.a, sources=[], mask=mask.copy(), priority=priority.copy()
                    )
                )

                def snapshot():
                    return [len(bank.words(nodes[j])) for j in look]

                def count(r, t):
                    w = bank.words(nodes[r])
                    return w.tobytes().count(3 + chart[r][1].index(t))

                def wait(r, t, n):
                    while count(r, t) < n:
                        assert not bank.settled
                        bank.advance(limit=1, reverse=reverse)
                    assert count(r, t) == n

                pulses = []
                for d in plan:
                    if not d.isdigit():
                        continue
                    if later:
                        while bank.credit[nodes[b]] < 3 * int(d):
                            assert not bank.settled
                            bank.advance(reverse=reverse, limit=1)
                    else:
                        wait(b, h, int(d))
                    before = snapshot()
                    actions = []
                    for station in (b,) if "a" in plan else (b, h):
                        ticket = lab["PAY"](bank, nodes[station])
                        actions.append(
                            None if ticket is None else list(map(int, ticket))
                        )
                    pulses.append([int(d), before, actions])
                assays = []
                for k in range(5, (10 if level == 202 else 7)):
                    for payer in (p, s) if later == 3 else (p,) if later == 2 else (s,):
                        wait(u, payer, k)
                        bids = [
                            lab["PRICE"]["purchase"](bank, nodes[b], bonus)
                            for bonus in (False, True)
                        ]
                        assays.append([k, snapshot(), bids])
                bank.advance(reverse=reverse)
                assert bank.settled
                books = {str(j): bank.words(nodes[j]).tobytes().hex() for j in rim}
                rows.append([level, reverse, flip, plan, pulses, assays, books])
    return json.dumps(rows, separators=(",", ":"), sort_keys=True).encode()


M = run_path(str(HERE / "midpoint.py"))


def archive(which):
    path, digest = ((FILE, DIGEST), (LATER, SECOND), (BOTH, FURTHER), (SHIFT, FINAL))[
        which
    ]
    data = decompress(path.read_bytes())
    assert sha256(data).hexdigest() == digest
    if "--native" in sys.argv:
        assert acquire(which) == data
    rows = json.loads(data)
    assert [r[:4] for r in rows] == [
        [level, rev, flip, plan]
        for level, rev in PANELS
        for flip in (False, True)
        for plan in (OTHER if which == 3 else CASES)
    ]
    return {tuple(r[:4]): r[4:] for r in rows}


def received(page):
    return sum(q >= 3 for q in page)


def check_launch(chart, at, books, pulses, original, plan):
    u, p, s, b, h, v, c = (at[i] for i in (2034, 2045, 1941, 2036, 1995, 1998, 2039))
    assert [line[0] for line in pulses] == [int(d) for d in plan if d.isdigit()]
    shots = []
    for i, (k, prefix, actions) in enumerate(pulses):
        before = dict(zip((u, p, s, b, h), prefix, strict=True))
        page = books[b][: before[b]]
        if original:
            assert page.count(3 + chart[b][1].index(h)) == k
        else:
            assert received(page) >= 3 * k and received(page[:-1]) < 3 * k
        assert page[-1] >= 3
        if not original and i == 0:
            assert received(page) == 3 * k
            assert books[u][: before[u]].count(3 + chart[u][1].index(s)) == k
        for ticket in actions:
            if ticket is None:
                continue
            a, z, out, inc, debit, credit = ticket
            assert chart[a][0][out] == z and chart[z][1][inc - 3] == a
            assert books[a][before[a]] == out
            assert debit == before[a] - received(books[a][: before[a]]) + 1
            n = books[a].count(out, 0, before[a] + 1)
            j = -1
            for _ in range(n):
                j = books[z].index(inc, j + 1)
            assert received(books[z][: j + 1]) == credit
            if z in before:
                assert j == before[z]
                before[z] += 1
            before[a] += 1
        assert len(actions) == (1 if plan.endswith("a") else 2)
        if original or i and plan in ("13", "24"):
            assert actions[0][:2] == [b, c] and not any(actions[1:])
        else:
            assert actions[0][:2] == [b, h]
            if not plan.endswith("a"):
                assert actions[1][:2] == [h, v]
                shots.append(k)
    return tuple(shots)


def quotes(chart, at, books, assays, level, which):
    u, p, s, b, h = (at[i] for i in (2034, 2045, 1941, 2036, 1995))
    payers = (p, s) if which == 3 else (p,) if which == 2 else (s,)
    slots = [(k, q) for k in range(5, 10 if level == 202 else 7) for q in payers]
    values = []
    for (k, prefix, offers), (n, payer) in zip(assays, slots, strict=True):
        assert k == n
        pos = prefix[0]
        w = books[u]
        code = 3 + chart[u][1].index(payer)
        assert w.count(code, 0, pos) == k and w[pos - 1] >= 3 and w[pos] < 3
        index = pos - 1
        while index and w[index - 1] >= 3:
            index -= 1
        assert code in w[index:pos]
        price, control = (P["LAB"]["BILL"](b, chart, o) for o in offers)
        assert price == control + 1 and offers[0][1] == offers[1][1]
        assert (offers[0][0][0] == 8) == (price == 12)
        assert int(offers[0][1][str(b)][:2], 16) == next(
            q for q in books[b][prefix[3] :] if q < 3
        )
        values.append(price)
    return values


def summary():
    M["algebra"]()
    archive_rows = [archive(i) for i in range(4)]
    stats = Counter()
    output = {}
    for level, rev in PANELS:
        high = level == 202
        middle, last = (14, 22) if high else (8, 13)
        sites = M["HIGH"] if high else M["LOW"]
        u, p, s, c = sites[:4]
        for flip in (False, True):
            chart, at = P["layout"](level, flip)
            panel = {}
            output[level, rev, flip] = panel
            for plan in CASES + OTHER:
                key = (level, rev, flip, plan)
                which = 2 if plan in CASES else 3
                shots, bids, raw = archive_rows[which][key]
                books = {int(k): bytes.fromhex(w) for k, w in raw.items()}
                assert all(max(w) < 6 for w in books.values())
                sent = check_launch(chart, at, books, shots, False, plan)
                prices = quotes(chart, at, books, bids, level, which)
                if which == 2:
                    old, more, original = archive_rows[1][key]
                    assert old == shots and all(
                        raw[k] == v for k, v in original.items()
                    )
                    cost_s = quotes(chart, at, books, more, level, 1)
                    cost_p = prices
                    failed, more, first = archive_rows[0][key]
                    control = {int(k): bytes.fromhex(w) for k, w in first.items()}
                    assert not check_launch(chart, at, control, failed, True, plan)
                    assert quotes(chart, at, control, more, level, 0) == [11] * len(
                        prices
                    )
                    assert all(
                        control[v] == books[v]
                        if plan == "-"
                        else control[v] == panel["-"]["books"][v]
                        for v in (p, s, u)
                    )
                else:
                    cost_p, cost_s = prices[::2], prices[1::2]

                # Test the conditional spacing on the actual launches.
                marks, edges = M["contacts"](chart, books, sites, 2 * last)
                assert M["witness"](edges)
                for k in range(1, last + 1):
                    assert (marks["P", k], marks["S", k]) == (2 * k - 1, 2 * k)
                    assert M["follow"](edges, "USU", 2 * k - 1) == 2 * k
                    if k < last:
                        assert M["follow"](edges, "UPU", 2 * k) == 2 * k + 1
                if sent:
                    M["certify"](marks, edges, sent[0] + 1, middle, last)
                    assert not M["witness"](edges, True)
                else:
                    assert M["witness"](edges, True)
                hits = {j for (x, _), j in marks.items() if x == "C"}
                bits = "".join(str(int(k in hits)) for k in range(1, 2 * last + 1))
                stop = 18 if high else 12
                expected = "10" * (stop // 2)
                for d in sent:
                    for j in range(2 * d + 1, stop, 4):
                        expected = expected[:j] + "1" + expected[j + 1 :]
                        if j + 1 < stop:
                            expected = expected[: j + 1] + "0" + expected[j + 2 :]
                assert bits[:stop] == expected
                if sent:
                    assert (
                        next(
                            k + 1
                            for k, b in enumerate(bits)
                            if b != panel["-"]["bits"][k]
                        )
                        == 2 * sent[0] + 2
                    )
                for k, (cp, cs) in enumerate(zip(cost_p, cost_s, strict=True), 5):
                    save = sum((k - d) % 2 == 0 for d in sent)
                    assert (cp, cs) == (10 - save, 11 + save)
                    assert 1 - int(bits[2 * k - 2]) == save
                    if k > 5:
                        assert int(bits[2 * k - 3]) == save
                        stats[which, "advance"] += 1
                    stats[which, "paired"] += 1
                if plan != "-":
                    blank = panel["-"]["books"]
                    for offset, station in enumerate((p, s), 1):
                        stop_at = (more if which == 2 else bids)[-1][1][offset]
                        assert blank[station][:stop_at] == books[station][:stop_at]
                panel[plan] = dict(
                    books=books,
                    bits=bits,
                    primary=cost_p,
                    secondary=cost_s,
                    launches=sent,
                    contacts=(marks, edges),
                )
            for v in (p, s):
                assert len({panel[d]["books"][v] for d in "1234"}) == 1
            if flip:
                for plan, r in panel.items():
                    plain = output[level, rev, False][plan]
                    assert r["contacts"] == plain["contacts"]
                    assert all(
                        P["reverse_intakes"](plain["books"][v]) == r["books"][v]
                        for v in sites
                    )
    for phase in (2, 3):
        assert stats[phase, "paired"] == 144 and stats[phase, "advance"] == 108
    print("288 pairs of bills, 216 predictions of the next saving. 108 of those held.")
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    summary()
