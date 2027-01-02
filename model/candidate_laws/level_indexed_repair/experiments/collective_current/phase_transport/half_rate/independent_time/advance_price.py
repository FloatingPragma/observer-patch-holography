"""Move funding at U and V between two appointments and match the receipts."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "late_capture.py"))
M = L["M"]
FILE = HERE / "advance_price.json.gz"
SIZES = (25, 26, 23)


DATES = [(u, v) for u in (None, False, True) for v in (False, True)]


def compare(bank, nodes, chart, roles, rev, sale, pages):
    import numpy as np
    from continuation import advance_reserved, reserve

    u, _, _, _, v, _, _, p, s, _, _ = roles

    def reach(b, payer, ordinal):
        code = 3 + chart[u][1].index(payer)
        while b.words(nodes[u]).tobytes().count(code) < ordinal:
            assert not b.settled
            b.advance(limit=1, reverse=rev)
        assert b.words(nodes[u]).tobytes().count(code) == ordinal

    reach(bank, s, 11)
    records = []
    # First repeat the V-only comparison. Then cross the two funding dates.
    for i, (early_u, early_v) in enumerate(DATES):
        funding = {nodes[v]: 1}
        if early_u is not None:
            funding[nodes[u]] = 1
        b = reserve(bank, funding)
        early = {nodes[w]: 1 for w, yes in ((u, early_u), (v, early_v)) if yes}
        late = {w: 1 for w in funding if w not in early}
        advance_reserved(b, early, limit=0)
        code = 3 + chart[u][1].index(p)
        while b.words(nodes[u]).tobytes().count(code) < 12:
            assert not b.settled
            advance_reserved(b, {}, limit=1, reverse=rev)
        advance_reserved(b, late, limit=0)
        assert not b.remaining
        assert b.words(nodes[u]).tobytes().count(code) == 12
        stamp = [len((bank if w in early else b).words(w)) for w in funding]
        assert b.funding_log == {
            (w, j): (1,) for w, j in zip(funding, stamp, strict=True)
        }
        cut = [len(b.words(nodes[w])) for w in roles]
        purchase = sale(b, 12, False)
        b.advance(reverse=rev)
        assert b.settled
        fields = b.stock, b.hand, b.sent, b.credit, b.debit
        if i in (0, 2):
            final = fields
        else:
            assert all(np.array_equal(x, y) for x, y in zip(fields, final, strict=True))
        records.append([stamp, cut, purchase, pages(b)])
    return [pages(bank), records]


def acquire():
    return (
        b"["
        + b",".join(
            M["acquire"](late=True if size == 25 else size, continuation=compare)
            for size in SIZES
        )
        + b"]"
    )


DIGEST = "4dcbd2afacb0591be3def75a23a038b2bf350dc446eabb8092114f4eff5f432c"


def unpack(roles, pages, cut=None):
    books = dict(zip(roles, map(bytes.fromhex, pages), strict=True))
    if cut is not None:
        assert all(j <= len(books[w]) for w, j in zip(roles, cut, strict=True))
        return {w: books[w][:j] for w, j in zip(roles, cut, strict=True)}
    return books


def link(chart, page, a, b):
    sent = page[a].count(chart[a][0].index(b))
    assert sent == page[b].count(3 + chart[b][1].index(a))
    return sent


def job(chart, roles, cut, purchase, k):
    u, c, x, h, _, y, d, _, _, ox, od = roles
    price, stock, end = M["check_sale"](chart, roles, cut, purchase)
    inside = (c, x, d)
    assert all(not stock[w] for w in inside)
    assert [M["issues"](end[w]) for w in inside] == [3 * k + 1, 3 * k, 3 * k + 2]
    external = tuple(tuple(t) for _, t in purchase[0] if t[1] not in inside)
    assert len(external) == 5
    (witness,) = (t for t in external if t[1] == u)
    assert witness[0] == c and witness[4] == 3 * k + 1
    assert link(chart, end, c, u) == k + 1
    assert link(chart, end, x, c) == k
    assert link(chart, end, d, c) == k + 1
    assert link(chart, end, c, x) == link(chart, end, c, d) == k
    assert price[x] == 0
    assert link(chart, cut, ox, x) == link(chart, cut, h, x) == k
    assert link(chart, cut, od, d) == k
    assert price[c] == k - link(chart, cut, u, c)
    assert price[d] == k - link(chart, cut, y, d)
    assert price.total() == 5 - sum(
        initial + len(cut[w]) - 2 * M["issues"](cut[w])
        for w, initial in zip(inside, (0, 0, 2), strict=True)
    )
    return (price[c], price[d]), external


def original():
    arrivals, totals = {}, {}
    n = 0
    for size, rows in [(0, M["read"](M["FILE"], M["DIGEST"]))] + [
        (r, L["rows"](r)) for r in SIZES
    ]:
        for lev, rev, pr, plan, cuts, pages, *_ in rows:
            chart, roles = M["layout"](lev, pr)
            u, c, x, h, _, y, d, _, _, ox, od = roles
            key = (size, lev, rev, pr)
            full = unpack(roles, pages)
            counts = [
                link(chart, full, a, b)
                for a, b in ((u, c), (h, x), (ox, x), (y, d), (od, d))
            ]
            assert totals.setdefault(key, counts) == counts
            for k, pos, purchase, _ in cuts:
                cut = unpack(roles, pages, pos)
                price, external = job(chart, roles, cut, purchase, k)
                assert next(t for t in external if t[1] == u)[5] == 3 * k
                if not size:
                    for a, b, j, _, i, r in external:
                        dates = arrivals.setdefault((*key, k, a, b, j, i), set())
                        dates.add(r)
                        if b == y:
                            assert (
                                a == d and i == 3 * k + 2 and r == 3 * k + 1 - price[1]
                            )
                n += 1
    assert n == 672 and len(arrivals) == 36 * 5
    assert sum(len(v) > 1 for v in arrivals.values()) == 36
    print(n, "original sales. Y's receiving ordinal changes in all 36 early groups.")


def verify():
    original()
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if "--native" in sys.argv:
        assert acquire() == raw
    total = changes = u_changes = 0
    signatures = set()
    for size, rows in zip(SIZES, json.loads(raw), strict=True):
        for record, old in zip(rows, L["rows"](size), strict=True):
            lev, rev, pr, plan, (before, pair), emitted = record
            assert record[:4] == old[:4] and emitted == old[6]
            chart, roles = M["layout"](lev, pr)
            u, c, x, h, v, y, d, p, s, _, _ = roles
            first = unpack(roles, before)
            ref = unpack(roles, old[5], old[4][-1][1])
            assert all(ref[w].startswith(first[w]) for w in roles)
            assert link(chart, first, s, u) == link(chart, first, p, u) == 11
            assert M["issues"](first[u]) == 33 and M["issues"](first[v]) == 34
            (outside,) = set(chart[v][1]) - {h, y}
            assert first[v].count(3 + chart[v][1].index(outside)) == 11

            def spare(w, opening):
                return opening + len(first[w]) - 2 * M["issues"](first[w])

            b = spare(u, 1)
            a = spare(v, 3)
            assert a in (1, 2, 3) and b in (1, 2)
            signatures.add((a, b))
            earlier = plan in ("5", "45", "56")
            assert a == 1 + earlier + (size == 26)
            assert b == 1 + (plan in ("6", "45", "56"))
            outcomes = []
            for i, ((eu, ev), (stamp, pos, purchase, pages)) in enumerate(
                zip(DATES, pair, strict=True)
            ):
                cut = unpack(roles, pages, pos)
                full = unpack(roles, pages)
                assert all(cut[w].startswith(first[w]) for w in roles)
                assert link(chart, cut, p, u) == 12
                expected = [len((first if ev else cut)[v])]
                if eu is not None:
                    expected.append(len((first if eu else cut)[u]))
                assert stamp == expected
                if not eu:
                    assert cut[u] == ref[u]
                    if not ev:
                        assert cut == ref and purchase == old[4][-1][2]
                if i in (0, 2):
                    base = full
                for w in roles:
                    assert sorted(full[w]) == sorted(base[w])
                price, tickets = job(chart, roles, cut, purchase, 12)
                assert price == (int(b + bool(eu) < 2), int(a + ev < 3))
                extra_return = int(bool(eu) and b == 2)
                assert link(chart, cut, s, u) == 11 + extra_return
                assert next(t for t in tickets if t[1] == u)[5] == 36 + extra_return
                assert link(chart, cut, v, y) == 12 + (a + ev >= 3)
                fresh = cut[y][len(first[y]) :]
                arrivals = [chart[y][1][op - 3] for op in fresh if op >= 3]
                assert fresh == bytes(sorted(fresh, key=lambda op: op < 3))
                assert (v in arrivals) == (a + ev >= 3)
                assert len(arrivals) - arrivals.count(v) == 35 - M["issues"](first[y])
                assert fresh.count(chart[y][0].index(d)) == int(v in arrivals)
                assert M["issues"](cut[u]) == 33 + b + bool(eu)
                assert M["issues"](cut[v]) == 34 + min(a + ev, 3)
                assert M["issues"](cut[y]) == 35 + (a + ev >= 3)
                if i == 0:
                    baseline = tickets
                assert [t[:5] for t in tickets] == [t[:5] for t in baseline]
                outcomes.append(price)
                total += 1
            changes += outcomes[0] != outcomes[1]
            u_changes += outcomes[2] != outcomes[4]
    print(total, changes, u_changes, sorted(signatures))
    assert (total, changes, u_changes, len(signatures)) == (360, 32, 24, 6)
    return total, changes, u_changes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
