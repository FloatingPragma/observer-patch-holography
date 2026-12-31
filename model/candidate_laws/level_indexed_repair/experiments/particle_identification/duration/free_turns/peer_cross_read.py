"""Cross two observed routes. No trigger orders or simulator times enter the reader."""

from collections import Counter
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path
import sys

V = run_path(str(Path(__file__).with_name("peer_memory.py")))
L, D, P, Z, X, Y, diff = (V[k] for k in ("L", "D", "P", "Z", "X", "Y", "diff"))
MISSED = "c954c340863b70f013ed254763cc16255a0270f1b2e6f318600916ca00b132df"
PAIRED = "8a0bdd53cd9885815de270d0d1b7d55f390516ea7de8984b0abb7f88e637418f"
BYPASS = "d67c3e058d9bc816d238d8e4ecf7007f7e3ad9132253d5876f72315b6a55761b"
SECOND = "1b71315914cb10009930f516d075857d28a69b1ac7d0beb826c447e647dad47e"
START = (102, 139, 1)
SIGNS = {"AA": 1, "BB": -1, "AB": 1, "BA": 1, "AA2": -1, "AA7": -1}


def edges(chart, row):
    books = row["books"]
    base = L["B"]["histories"](chart, books, set(map(int, books)))
    return [(a, b, V["keep"](row, k), p) for a, b, k, p in base]


def opening(chart, row, u, *entries):
    # Station 0 can pay or receive. Keep the two kinds of entry distinct.
    out, incoming = chart[u]
    tape = bytes.fromhex(row["books"][str(u)])
    assert [(out[c],) if c < 3 else incoming[c-3] for c in tape[:len(entries)]] == list(entries)


def arms(chart, row, stop, bypass=False, start=START):
    """Trace to the same receipt, through each of the two payers at the meeting."""
    if bypass:
        u, v, left, right = (2, 11, 9, 1) if stop == "A" else (21, 36, 8, 38)
    else:
        u, v, left, right = (9, 20, 18, 2) if stop == "A" else (3, 8, 0, 10)
    opening(chart, row, u, min(left, right), max(left, right), (v,))
    panel = edges(chart, row)
    outer = 106 if start == START else 50
    for skip, next_home in ((right, 102), (left, outer)):
        graph = P["graph"]([e for e in panel if e[0] != (skip, u, 1)])
        terms = L["S"]["span"](graph, start, (u, v, 1))
        assert terms and set(terms.values()) == {1}
        assert [k[3] for k in terms if k[:2] == start[:2]] == [next_home]
        yield terms


def crossing(chart, rows, times, bypass=False, start=START, lines=None):
    assert rows.keys() == SIGNS.keys() | {"early", "late"}
    for row in rows.values():
        L["issued"](chart, row)
        assert not row["prefix"]
        if start == START:
            assert row["grants"] == [[178, 20, 1], [102, 66, 1]]
            opening(chart, row, 139, 102, 178, (102,), (106,))
        else:
            assert start == (50, 73, 1) and row["grants"] == [[50, 140, 1], [102, 69, 1]]
            opening(chart, row, 73, 50, 102, (50,), (102,))
    if bypass:
        opening(chart, rows["early"], 2, 9, (11,), 1)
        opening(chart, rows["late"], 2, 1, (11,), 9)
    else:
        opening(chart, rows["early"], 9, 18, (20,), 2)
        opening(chart, rows["late"], 9, 2, (20,), 18)
    inner, outer = {}, {}
    for key, sign in SIGNS.items():
        first, second = arms(chart, rows[key], key[1], bypass, start)
        if bypass:
            avoid_contact(first, second, both=start != START)
        if lines is not None:
            lines.append(tuple({(k[1], k[3]) for k in arm} for arm in (first, second)))
        P["add"](inner, first, sign)
        P["add"](outer, second, sign)
    assert not outer
    # The six meetings force inner to vanish. Move T2 and T7 to the
    # other side. The twelve remaining terms and T1 must sum to 7g.
    for n in (2, 7):
        P["add"](inner, diff(times[n], times[1]))
    rest = diff(inner, times[1])
    assert len(rest) == 12 and set(rest.values()) == {1}
    return rest


# Nonnegative increments of possible dates for the upper limit. Each
# passage to a receipt from u at v adds the value below, otherwise zero.
COST = {
    (1, 2): 6, (14, 29): 5, (39, 20): 1, (48, 29): 1, (50, 31): 1, (50, 73): 1,
    (56, 83): 1, (71, 46): 1, (71, 100): 1, (73, 48): 1, (73, 102): 1, (75, 104): 1,
    (77, 50): 1, (79, 52): 7, (83, 110): 1, (83, 114): 1, (94, 67): 2, (96, 71): 1,
    (104, 137): 1, (110, 79): 1, (133, 98): 2, (137, 102): 1, (145, 108): 1, (145, 184): 1,
    (147, 110): 1, (174, 219): 1, (184, 147): 1, (184, 231): 1, (186, 145): 1, (188, 147): 1,
    (188, 151): 1,
}


def entries(chart, books):
    """Match both ends by direction and occurrence, retaining local entry order."""
    for h, raw in books.items():
        u, count, word = int(h), Counter(), []
        for op in bytes.fromhex(raw):
            pair = (u, chart[u][0][op]) if op < 3 else (chart[u][1][op-3], u)
            count[pair] += 1
            word.append(((*pair, count[pair]), op < 3))
        yield word


def split(chart, rows):
    """Keep the same receipt dates while varying a uniform transit delay."""
    parents, cases = {}, []
    for row in rows:
        books = row["books"]
        panel = edges(chart, row)
        rank = P["ranks"](chart, books, panel)
        words = list(entries(chart, books))
        for word in words:
            for (a, issued), (b, next_issued) in zip(word, word[1:]):
                assert rank[a] <= rank[b]
                if rank[a] == rank[b]:
                    assert issued == next_issued
                    parents.setdefault(b[:2], set()).add(a[:2])
        cases.append((words, rank, panel))
    height = Counter()
    for b in TopologicalSorter(parents).static_order():
        height[b] = max((height[a]+1 for a in parents.get(b, ())), default=0)
    assert max(height.values()) == 2 and height[X[:2]] == height[Y[:2]] == height[52, 79] == 0
    assert len(cases) == 83 and sum(len(panel) for _, _, panel in cases) == 10492

    # For 0 < tau < 1 and 0 < delta < (1-tau)/2 every rank change
    # dominates the height and issue corrections. At a tie only height
    # changes. Check the two examples in integer thousandths as well.
    seen = {}
    for words, rank, panel in cases:
        dates = {e: 1000*k + height[e[:2]] for e, k in rank.items()}
        for a, b, k, _ in panel:
            label = (k[0], k[1], k[3])
            assert label == (*a[:2], b[1]) and a[1] == b[0]
            assert rank[b] == rank[a]+1
            duration = dates[b]-dates[a]
            assert seen.setdefault(label, duration) == duration
        for tau in (3, 997):
            for word in words:
                local = [dates[e] - tau*issued for e, issued in word]
                assert all(x < y for x, y in zip(local, local[1:]))
    return height


def slopes(chart, row, panel, cost, mark=None):
    """Construct a shift preserving the whole local order, including untimed payments."""
    bounds = []
    for word in entries(chart, row["books"]):
        prev = None
        for dest, issued in word:
            if prev is not None and dest[1] != 6452:
                bounds.append((prev, dest, 0))
            if not issued:
                prev = dest
    shifts = Counter()
    if cost is not None:
        for a, b, _, _ in panel:
            t = cost.get(b[:2], 0)
            bounds.extend(((a, b, t), (b, a, -t)))
    else:
        shifts[Y] = shifts[29, 16, 1] = 1
        if mark and any(b == Y for a, b, _, _ in panel):
            shifts[(*mark, 1)] = 1
    for _ in range(len(bounds)+1):
        changed = False
        for a, b, t in bounds:
            if shifts[b] < shifts[a]+t:
                shifts[b] = shifts[a]+t
                changed = True
        if not changed:
            assert all(shifts[b] >= shifts[a]+t for a, b, t in bounds)
            return shifts
    raise AssertionError("Incompatible shift")


def witnesses(chart, original, extra, times, contact):
    partner = {(10, 3): (139, 102), (139, 106): (139, 102), (25, 10): (104, 75)}[contact]
    seen, changes, stretch = {}, {}, {}
    slips = {}
    for index, row in enumerate(original + extra):
        panel = edges(chart, row)
        for sign, dates in D["dates"](chart, row["books"], panel, [], seen):
            if "purchase" in row:
                assert D["minus"](dates[Y], dates[X]) == (210-8*sign, 26-2*sign)
        # One direction approaches the upper endpoint. A second raises
        # every T by one, at the cost of discrepancies on a single contact.
        high = slopes(chart, row, panel, COST)
        move = index >= len(original) and contact != (10, 3)
        slip = slopes(chart, row, panel, None, contact if move else None)
        costs = {contact: 1, partner: 1} if move or contact == (10, 3) else {}
        slow = slopes(chart, row, panel, costs)
        for a, b, k, _ in panel:
            value = high[b]-high[a]
            assert changes.setdefault(k, value) == value
            value = slow[b]-slow[a]
            assert stretch.setdefault(k, value) == value
            slips.setdefault(k, set()).add(slip[b]-slip[a])
        if index == len(original)-1:
            assert all(len(s) == 1 for s in slips.values())
        if "purchase" in row:
            assert high[Y]-high[X] == 19 and slip[Y]-slip[X] == 1 and slow[Y] == slow[X]
    conflicts = [k for k, s in slips.items() if len(s) > 1]
    assert len(conflicts) == (3 if contact == (139, 106) else 2)
    for k in conflicts:
        assert (k[1], k[3]) == contact
        assert slips[k] == {0, 1} and stretch[k] == 1
    for n, span in times.items():
        assert sum(changes[k]*v for k, v in span.items()) == 6+n
        assert all(not stretch[k] and len(slips[k]) == 1 for k in span)
        assert sum(next(iter(slips[k]))*v for k, v in span.items()) == 1


def certificate(chart, rows, paired, times):
    """Bound the effect of pairwise additive errors by integer cancellation."""
    # The target is 12 times the work interval less 19 times the difference
    # of the long and short calibration intervals. Add only zero circuits.
    # We keep occurrences separate until the cancellations within each run.
    weights = {
        "1/0/0": 17, "13/8/4": 7, "2/0/1": -17, "2/1/0": 5,
        "3/1/1": 2, "3/2/0": -2, "4/2/1": 2, "4/3/0": -2,
        "5/3/1": 2, "5/4/0": -2, "6/1/4": -7, "6/4/1": 2,
        "6/5/0": 5, "7/5/1": -5, "7/6/0": -7, "8/6/1": 7,
        "8/7/0": -7, "9/7/1": 7, "9/8/0": -7,
    }
    total = {}
    cost = 0

    def count(terms):
        nonlocal cost
        P["add"](total, terms)
        cost += sum(v for v in terms.values() if v > 0)

    count({k: 12*v for k, v in times[13].items()})
    for key, weight in weights.items():
        n = int(key.split("/")[0])
        (t, h, r, x, a), panel = V["panel"](chart, rows[key], L["START"])
        assert times[n] == t
        # No delay label represents two different passages on these paths.
        assert len(panel) == len(set().union(t, h, r, x, a))
        circuit = diff(diff(P["add"](P["add"](t.copy(), h), x), r), a)
        terms = {k: weight*v for k, v in circuit.items()}
        P["add"](terms, t, {"1/0/0": 19, "13/8/4": -19}.get(key, 0))
        count(terms)
    for key, sign in SIGNS.items():
        left, right = arms(chart, paired[key], key[1])
        labels = left.keys() | right.keys()
        assert len(labels) == len(left)+len(right)
        assert sum(k in labels for _, _, k, _ in edges(chart, paired[key])) == len(labels)
        count({k: 12*sign*v for k, v in diff(right, left).items()})
    assert len(total) == 12 and set(total.values()) == {-12}
    assert cost == 4508 and sum(times[13].values()) == 26


def avoid_contact(*spans, both=False):
    for span in spans:
        assert all({k[1], k[3]} != {10, 3} for k in span)
        if both:
            assert all({k[1], k[3]} != {139, 106} for k in span)


def common_contacts(chart, original, extra, lines, times):
    """Test one faulty contact at a time, retaining all other exact ties."""
    left, right = [set.intersection(*side) for side in zip(*lines, strict=True)]
    assert left == {(139, 102), (102, 137), (137, 104), (104, 141), (141, 104), (104, 75)}
    assert right == {(106, 143), (143, 174), (71, 46), (46, 27), (27, 12), (12, 25), (25, 10)}
    # A common increase over all trials plus six steps on each crossing arm.
    always = {(106, 143): 1, (143, 174): 1, (225, 182): 1, (141, 104): 2, (81, 54): 2}
    added = Counter(left | (right - {(106, 143), (143, 174)}))
    added[25, 10] += 1
    slow, changes = {}, {p: {} for p in left | right}
    for i, row in enumerate(original + extra):
        panel = edges(chart, row)
        trial = i >= len(original)
        costs = Counter(always)
        if trial:
            costs.update(added)
        d = slopes(chart, row, panel, costs)
        for a, b, k, _ in panel:
            value = d[b]-d[a]
            assert slow.setdefault(k, value) == value
        has_return = any(b == Y for a, b, _, _ in panel)
        # On the inner side choose the mismatch on the trials missing Y.
        # On the outer side choose the mismatch on the trials containing Y.
        for contact, mapping in changes.items():
            if trial and contact in left and not has_return:
                slip = slopes(chart, row, panel, {contact: 1, (25, 10): 1})
            else:
                mark = (25, 10) if contact in left else contact
                slip = slopes(chart, row, panel, None, mark if trial else None)
            for a, b, k, _ in panel:
                mapping.setdefault(k, set()).add(slip[b]-slip[a])
    for contact, mapping in changes.items():
        bad = [k for k, s in mapping.items() if len(s) > 1]
        assert bad
        for k in bad:
            assert (k[1], k[3]) == contact and mapping[k] == {0, 1} and slow[k] > 0
        for span in times.values():
            assert all(not slow[k] and len(mapping[k]) == 1 for k in span)
            assert sum(next(iter(mapping[k]))*v for k, v in span.items()) == 1


def check():
    chart, *_ = Z["inputs"]()
    # Discard every triggered trial, including the two original order constraints.
    rows = {k: r for k, r in P["new_cases"](chart, "memory", V["FIRST"]).items()
            if not r.get("prefix")}
    assert len(rows) == 27 and "work" in rows
    times = V["calibrate"](chart, rows)
    work = rows["work"]
    V["W"]["mount"](chart, work)
    _, route, _, inside = V["W"]["read"](chart, work["books"])
    assert V["attach"](work, inside) == times[13]
    V["W"]["prices"](chart, work, route)
    missed = P["new_cases"](chart, "cross", MISSED)
    paired = P["new_cases"](chart, "paired", PAIRED)
    assert missed.keys() == paired.keys()
    for row in missed.values():
        L["issued"](chart, row)
        opening(chart, row, 102, (137,))
        opening(chart, row, 139, 178, (102,), 102)
    lines = []
    crossing(chart, paired, times, lines=lines)
    certificate(chart, rows, paired, times)
    extra = [*paired.values(), *missed.values()]
    original = list(rows.values())
    witnesses(chart, original, extra, times, (10, 3))

    bypass = P["new_cases"](chart, "bypass", BYPASS)
    avoid_contact(inside, both=True)
    for name, row in rows.items():
        if name[0].isdigit():
            spans, _ = V["panel"](chart, row, L["START"])
            avoid_contact(*spans)
    crossing(chart, bypass, times, bypass=True, lines=lines)
    extra.extend(bypass.values())
    witnesses(chart, original, extra, times, (139, 106))

    second = P["new_cases"](chart, "second", SECOND)
    trials = {key: row for key, row in second.items() if not key[0].isdigit()}
    calibration = {key: row for key, row in second.items() if key not in trials}
    assert len(calibration) == 24
    other = V["calibrate"](chart, calibration, other=(270, 2))
    assert other == times
    for row in calibration.values():
        opening(chart, row, 221, 176, 270, (176,), (178,))
        spans, _ = V["panel"](chart, row, L["START"])
        avoid_contact(*spans, both=True)
    crossing(chart, trials, other, bypass=True, start=(50, 73, 1), lines=lines)
    original.extend(calibration.values())
    extra.extend(trials.values())
    witnesses(chart, original, extra, times, (25, 10))
    common_contacts(chart, original, extra, lines, times)
    split(chart, original + extra)
    print("No trigger orders. Twelve positive delays and T1 give 7g. Both limits checked.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
