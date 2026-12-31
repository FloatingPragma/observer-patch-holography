"""Audit the pulse selector from local books. No service timestamps enter."""

from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path
import sys

K = run_path(str(Path(__file__).with_name("peer_cross_read.py")))
L, V, P, Z, X, Y, diff = (K[k] for k in ("L", "V", "P", "Z", "X", "Y", "diff"))
PULSE = "568c0b26c754fdd1fde8f3935e1ad8d759f9eec0d4d48dc694ddc10b2e870812"
COMMON = "eb0e900add75161d16f7353c0d88de8ab320384ad4c683dd2e096524381ee5eb"
END = (16, 7, 1)
OUTPUT = (139, 106, 1)
SECOND = (221, 178, 2)
THIRD = (221, 178, 3)


def span(panel, a, b, omit=None):
    graph = P["graph"]([e for e in panel if e[0] != omit])
    terms = L["S"]["span"](graph, a, b)
    assert terms and set(terms.values()) == {1}
    return terms


def read(chart, row, dose, i, d):
    """Check the selected credit, then open 16's book."""
    opening = K["opening"]
    L["W"]["preparation"](chart, row)
    assert not row["prefix"]
    version = 11 + len(bytes.fromhex(row["paid"]["221"]))
    assert row["grants"] == [[221, version, dose]]
    exits = [139, 225, 221]
    choice = d + int(dose == 4)
    selected = exits[-choice:] + exits[:-choice]
    opening(chart, row, 178, 221, (selected[0],), 221, (selected[1],), 221, (selected[2],))
    opening(chart, row, 139, 178, (106,))
    opening(chart, row, 106, 139, (143,))
    if dose == 5:
        opening(chart, row, 176, 221, (137,), 221, (221,))
        opening(chart, row, 270, 221, (221,), 221, (327,), 221, (325,))
        opening(chart, row, 225, 178, (274,))
        opening(chart, row, 274, 225, (331,))
        for u, payer in ((325, 270), (327, 270), (331, 274)):
            opening(chart, row, u, payer)
            assert len(row["books"][str(u)]) == 2
    else:
        opening(chart, row, 176, 221, (221,), 221, (223,))
        joint = (176, 178, 270) if d == 0 else (176, 270)
        opening(chart, row, 221, (178,), (270,), (176,), *joint, (178,), (270,), (176,))
    expected = (7, 29, (7,)) if i == d else (7 if i < d else 29, (7,))
    opening(chart, row, 16, *expected)
    opening(chart, row, 52, 33, (79,), 79, (35,))
    return K["edges"](chart, row)


def independent(chart, rows):
    """Derive the arithmetic progression without any earlier timing equations."""
    intervals, classes = {}, defaultdict(set)
    assert len(rows) == 176
    for j in range(9):
        for s in range(5):
            n = 1+j+s
            if n == 13:
                continue
            residual = []
            for i in range(2):
                for d in range(2):
                    row = rows[f"{j}/{s}/{i}/{d}"]
                    panel = read(chart, row, 4, i, d)
                    inside = span(panel, X, Y)
                    assert intervals.setdefault(n+i, inside) == inside
                    if i != d:
                        continue
                    # Both paths start on the same receipt and finish on
                    # the same receipt. Drop the other input at the meeting.
                    left = span(panel, L["START"], END, (29, 16, 1))
                    right = span(panel, L["START"], END, (7, 16, 1))
                    assert inside.keys() <= left.keys()
                    first = (221, 176, 2)
                    # Split out the early offset, local return and late response.
                    offset = diff(span(panel, L["START"], SECOND), span(panel, L["START"], first))
                    tail = span(panel, THIRD if d else SECOND, OUTPUT)
                    gap = span(panel, SECOND, THIRD) if d else {}
                    assert len(gap) == 2*d and gap.keys() <= right.keys()
                    outside = diff(span(panel, OUTPUT, END, (7, 16, 1)),
                                   diff(span(panel, first, END, (29, 16, 1)), inside))
                    if not d:
                        baseline = outside
                    assert outside == baseline
                    response = diff(diff(offset, gap, -1), tail, -1)
                    assert diff(right, diff(left, inside)) == diff(outside, response, -1)
                    residual.append(diff(right, diff(left, inside)))
            delta = diff(residual[1], residual[0])
            assert len(delta) == 10
            classes[frozenset(delta.items())].add(n)

    # Each class fixes T(n+1)-T(n) to the same signed sum. The overlaps
    # are nonempty, so all twelve differences agree.
    assert sorted(classes.values(), key=min) == [
        set(range(1, 9)), set(range(5, 11)), set(range(7, 13))]
    assert set(intervals) == set(range(1, 14))
    return intervals


def response(chart, rows, intervals):
    """Take differences of the two dates across the three selector settings."""
    opening = K["opening"]
    assert len(rows) == 102
    opening(chart, rows["near"], 52, 33, (79,), 35)
    opening(chart, rows["original/0"], 16, 7, 29, (7,))
    opening(chart, rows["original/2"], 29, 48, (16,))
    opening(chart, rows["original/2"], 16, 29, (7,), 7)
    for k in range(11):
        baseline = None
        for i in range(3):
            for d in range(3):
                row = rows[f"{k}/{i}/{d}"]
                panel = read(chart, row, 5, i, d)
                inside = span(panel, X, Y)
                assert intervals[k+1+i] == inside
                if i == d:
                    left = span(panel, (221, 176, 1), END, (29, 16, 1))
                    right = span(panel, OUTPUT, END, (7, 16, 1))
                    assert inside.keys() <= left.keys()
                    terms = diff(left, inside), right
                    if baseline is None:
                        baseline = terms
                    assert baseline == terms


def pulse_slopes(rank, dose, third):
    """Two weakly ordered additions to both dates of each delivery."""
    # On a four-grant third selection leave the first wave and pulse
    # two in place. The branches through 176 and 178 can both wait.
    early = {SECOND, (221, 178, 1), (221, 176, 1), (221, 270, 1), (270, 221, 1),
             (176, 221, 1), (178, 225, 1), (225, 274, 1), (274, 331, 1)}
    longer = {e: int(dose == 4 and third and e not in early) for e in rank}

    # Speed up the local echo relative to the rest of the comparison.
    shorter = rank.copy()
    if dose == 5:
        shorter[176, 221, 1] -= 1
    if dose in (4, 5) and third:
        shorter[178, 221, 1] -= 1
        shorter[THIRD] -= 2
    return longer, shorter


def ratios(chart, cases, height, intervals):
    """Verify both rays on every order and delay, then evaluate g and W."""
    slopes = {}
    controls = Counter()
    for row, words, panel, rank, key in cases:
        dose = next((n for h, _, n in row.get("grants", []) if h == 221), 0)
        third = bytes.fromhex(row["books"].get("178", ""))[:2] == bytes(
            [3+chart[178][1].index(221), chart[178][0].index(225)])
        longer, shorter = pulse_slopes(rank, dose, third)
        base = {a: 1000*k + height[key[a]] for a, k in rank.items()}
        for direction in (longer, shorter):
            for word in words:
                assert all(direction[a] <= direction[b] for (a, _), (b, _) in zip(word, word[1:]))
        for a, b, label, _ in panel:
            value = tuple(q[b]-q[a] for q in (base, longer, shorter))
            assert min(value) >= 0 and slopes.setdefault(label, value) == value
        if dose == 4:
            selected = THIRD if third else SECOND
            for i, q in enumerate((base, longer, shorter)):
                controls[i, third, q[SECOND]-q[221, 176, 2],
                         q[selected]-q[SECOND], q[OUTPUT]-q[selected]] += 1
    assert len(slopes) == 1481 and all(v[0] > 500 for v in slopes.values())
    # The entries are the base and the two slopes, in that order.
    for n, span_terms in intervals.items():
        total = tuple(sum(slopes[k][j]*v for k, v in span_terms.items()) for j in range(3))
        assert total == (2000*n, 0, 2*n)
    assert controls == {(0, False, -2, 0, 2001): 88, (0, True, -2, 2000, 2001): 88,
                        (1, False, 0, 0, 0): 88, (1, True, -1, 1, 0): 88,
                        (2, False, 0, 0, 2): 88, (2, True, 0, 0, 4): 88}


def witnesses(chart, original, five, four, intervals):
    """Construct a strict timing and check two families of alternatives."""
    parents, cases = defaultdict(set), []
    for row in [*original, *five, *four]:
        # A funded 221 issues in a different order from the old two-way fork.
        funded = any(h == 221 and dose >= 4 for h, _, dose in row.get("grants", []))
        panel = K["edges"](chart, row)
        rank = P["ranks"](chart, row["books"], panel)
        key = {a: (*a[:2], funded and a[0] == 221) for a in rank}
        words = list(K["entries"](chart, row["books"]))
        for word in words:
            for (a, issued), (b, next_issued) in zip(word, word[1:]):
                assert rank[a] <= rank[b]
                if rank[a] == rank[b]:
                    assert issued == next_issued
                    parents[key[b]].add(key[a])
        cases.append((row, words, panel, rank, key))
    height = Counter()
    for b in TopologicalSorter(parents).static_order():
        height[b] = max((height[a]+1 for a in parents[b]), default=0)
    assert max(height.values()) == 3 and len(cases) == 358
    assert sum(len(panel) for _, _, panel, _, _ in cases) == 49198

    for _, words, _, rank, key in cases:
        for word in words:
            local = [1000*rank[a]+height[key[a]]-500*issued for a, issued in word]
            assert all(x < y for x, y in zip(local, local[1:]))
    ratios(chart, cases, height, intervals)


def check():
    chart, *_ = Z["inputs"]()
    four = P["new_cases"](chart, "common", COMMON)
    intervals = independent(chart, four)
    five = P["new_cases"](chart, "pulse", PULSE)
    response(chart, five, intervals)
    old = {k: row for k, row in P["new_cases"](chart, "memory", V["FIRST"]).items()
           if not row.get("prefix")}
    assert intervals == V["calibrate"](chart, old)
    paired = P["new_cases"](chart, "paired", K["PAIRED"])
    assert len(K["crossing"](chart, paired, intervals)) == 12
    work = old["work"]
    _, _, _, inside = V["W"]["read"](chart, work["books"])
    assert V["attach"](work, inside) == intervals[13]
    original = [*old.values(), *paired.values()]
    for name in ("cross", "bypass", "second"):
        pin = K["MISSED" if name == "cross" else name.upper()]
        original.extend(P["new_cases"](chart, name, pin).values())
    tests = [r for k, r in five.items() if k.count("/") == 2]
    witnesses(chart, original, tests, four.values(), intervals)
    print("All 275 opening orders. Twelve equal increments. Every positive pulse gap ratio fits.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
