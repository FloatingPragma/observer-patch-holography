"""Two local timing comparisons and common interval controls on the full books."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "ping.py"))
IDS = P["IDS"]
SHA = "36cad0aa12aeb31de24d36a6495097f063035684a34c3f17423227264cfec2ed"
EXTRA = "1180470d2d7a1ea30551fa112f477d07168a211384b47b669e2d1175d6a7867f"
LINE = {
    38: 0,
    23: 40001,
    10: 80002,
    3: 120003,
    8: 80003,
    21: 40002,
    40: 80001,
    19: 120004,
}


def panel():
    expected = set(product(permutations((10, 38, 40)), (False, True), range(7)))
    groups = defaultdict(dict)
    rows = P["read"](HERE / "eighth.json.gz", SHA)
    extras = P["read"](HERE / "ninth.json.gz", EXTRA)
    for row, extra in zip(rows, extras, strict=True):
        order, flip, a, (bill, pages), raw, pair1, pair2 = row
        key = tuple(order), flip
        expected.remove((*key, a))
        assert extra[:3] == row[:3]
        b, p, slots, known = P["trace"](order, flip, raw, pair1)
        P["price"]((9, bill, pages), 9, 6 - a, slots, 0)
        pairs = {(38, 21): pair1, (40, 23): pair2}
        for u, v, x, y in extra[3]:
            assert (u, v) not in pairs
            pairs[u, v] = (x, y)
        assert set(pairs) == set(product((8, 10, 38, 40), (3, 19, 21, 23)))
        for (u, v), (x, y) in pairs.items():
            assert x == [z[IDS.index(v)] for z in known[u]]
            assert y == [z[IDS.index(u)] for z in known[v]]
        groups[key][a] = b, p, known, sum(bill)
    assert not expected
    return groups


def past(arm, target):
    # Traverse the signed causal past. Laboratory grants have no signed opcode.
    books, payer, _, _ = arm
    end = defaultdict(int)
    work = [target]
    while work:
        u, j = work.pop()
        if j > end[u]:
            work.extend(
                payer[u, i] for i in range(end[u] + 1, j + 1) if (u, i) in payer
            )
            end[u] = j
    return tuple(books[u][: end[u]] for u in IDS)


def compare(group):
    def word(u, j, a, with_marks=True):
        b, _, known, _ = group[a]
        s = b[u][:j]
        n = sum(d >= 3 for d in s)
        return s, tuple(known[u][:n]) if with_marks else ()

    assert len({word(23, 30, a) for a in group}) == 1
    assert len({word(40, 44, a, False) for a in group}) == 1
    assert len({word(40, 41, a) for a in group}) == 1
    for u, j in ((8, 34), (21, 10)):
        assert len({word(u, j, a) for a in range(1, 7)}) == 1
        prefixes = {past(group[a], (u, j)) for a in range(1, 7)}
        assert len(prefixes) == 1
        assert len(prefixes.pop()[IDS.index(38)]) == (12 if u == 8 else 7)
    for a, (b, p, known, cost) in group.items():
        w = [src for (u, _), src in p.items() if u == 38]
        assert w[4] == (23, 24) and w[6:8] == [(23, 30), (23, 36)]
        report = known[40][sum(x >= 3 for x in b[40][:42]) - 1][IDS.index(23)]
        assert p[40, 42] == (23, 33 + (cost <= 4))
        assert report == 17 + (cost <= 4)
        at = {src: dest for dest, src in p.items()}
        assert at[40, 33] == (23, 25) and at[40, 37] in ((23, 27), (23, 28))
        u, j = at[40, 44]
        assert u == 23 and j in ((35,) if report == 17 else (37, 38))
        assert w[2] == (21, 4) and w[5] == (21, 10)
        assert at[8, 10] == (21, 3) and at[8, 23] == (21, 9)
        if a:
            assert w[8] == (21, 16 + (a == 2))
            v, k = at[8, 34]
            assert v == 21 and (k < w[8][1] if cost >= 4 else k > w[8][1])

            # Two separate registrations. This next receipt can tell the arms apart.
            assert b[8][34] >= 3
            z = known[8][sum(x >= 3 for x in b[8][:35]) - 1]
            assert ((z[IDS.index(21)], z[IDS.index(23)]) in ((6, 12), (9, 18))) == (
                a <= 2
            )


def dates(group, link, gap, ticks, common, waiting=False):
    # Equal keys force identical dates on the stated local prefixes.
    # These are example units for a feasibility proof.
    starts = {}
    edges = []
    paths = {}
    for arm, (books, payer, known, _) in group.items():
        ids = {}
        for u, s in books.items():
            prefix = (u,) if common else (u, arm)
            tick = 0
            for j, d in enumerate(s, 1):
                if common and u == 38 and j == 10:
                    prefix += (("grant", arm),)
                prefix += (d,)
                if d >= 3:
                    if common and u in (3, 21, 40):
                        peer = {3: 8, 21: 38, 40: 23}[u]
                        prefix += ((known[u][tick][IDS.index(peer)],),)
                    tick += 1
                    if u == 38 and tick <= ticks:
                        starts[prefix] = 200000 * tick
                if u == 38 and j == 9 and (common or not arm[0]):
                    starts[prefix] = 1200000 - gap
                ids[u, j] = prefix
                if j > 1:
                    edges.append((ids[u, j - 1], prefix, 1))
        for (u, j), (v, k) in payer.items():
            d = link(v, u)
            x, y = ids[v, k], ids[u, j]
            edges.append((x, y, d))
            if not waiting:
                edges.append((y, x, -d))
        paths[arm] = ids
    val = defaultdict(lambda: -(10**9), starts)
    for _ in range(len(edges) + 1):
        changed = False
        for u, v, d in edges:
            if val[v] < val[u] + d:
                assert v not in starts
                val[v] = val[u] + d
                changed = True
        if not changed:
            break
    else:
        raise AssertionError("No common dates")
    out = {}
    for arm, (books, payer, _, _) in group.items():
        t = {event: val[node] for event, node in paths[arm].items()}
        for u, s in books.items():
            assert all(t[u, j] < t[u, j + 1] for j in range(1, len(s)))
        for (u, j), (v, k) in payer.items():
            excess = t[u, j] - t[v, k] - link(v, u)
            assert excess >= 0 if waiting else excess == 0
        w = [t[u, j] for u, j in payer if u == 38]
        assert w[:ticks] == [200000 * j for j in range(1, min(len(w), ticks) + 1)]
        if common or not arm[0]:
            assert w[5] - t[38, 9] == gap
        out[arm] = t
    return out


def tight(u, v):
    return 40010 if {u, v} == {38, 23} else 40000


def ratios(group, dates):
    thresholds = set()
    for a, (b, p, _, _) in group.items():
        t = dates[a]
        w = [t[u, j] for u, j in p if u == 38]
        at = {src: dst for dst, src in p.items()}
        e = at[40, 37]
        x = Fraction(t[40, 44] - t[40, 33], t[40, 37] - t[40, 33])
        bound = (t[23, 25] - t[23, 24] + x * (t[e] - t[23, 25])) / (
            t[23, 30] - t[23, 24]
        )
        r8 = Fraction(w[7] - w[4], w[6] - w[4])
        assert r8 > bound if a <= 1 else r8 < bound
        if a:
            y = Fraction(t[8, 34] - t[8, 23], t[8, 23] - t[8, 10])
            q = (y * (t[21, 9] - t[21, 3]) - (t[21, 10] - t[21, 9])) / (
                t[21, 10] - t[21, 4]
            )
            thresholds.add(q)
            r9 = Fraction(w[8] - w[5], w[5] - w[2])
            assert r9 > q if a <= 2 else r9 < q
    assert len(thresholds) == 1


def check():
    ping = P["check"]()
    for key, group in panel().items():
        compare(group)
        for arm, a in (((None, 0), 0), ((0, 0), 2)):
            assert group[a][:2] == ping[key][arm][:2]

        def shorter(u, v):
            return tight(u, v) - 20000

        for link in (shorter, lambda u, v: abs(LINE[u] - LINE[v])):
            ratios(group, dates(group, link, 1, 8, True))
        dates(group, shorter, 1, 100, True, waiting=True)
        solo = {arm: (x, y, None, None) for arm, (x, y, _) in ping[key].items()}
        for gap in (80003, 199999):
            dates(solo, tight, gap, 100, False)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print(
        "84 ordinary settings, 16 registrations each. Both timing tests and controls passed."
    )
