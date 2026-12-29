"""Check the two-hop obstruction and one compatible family of finer dates."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations

INSIDE = {1, 2, 4, 15, 30}
SCALE = 45600
PERIOD = 84 * SCALE
HOP = 3534
WAIT = 456


def spans(records, sent, got):
    """Measure 2 -> 1 -> 4. Only contacts on this turn enter the ratio test."""
    rows = []
    for i, (home, _, _, op, ticket, _) in enumerate(records):
        if home == 1 and op == 5 and records[i + 1][3] == 1:
            a = records[sent[ticket]]
            b = records[got[records[i + 1][4]]]
            assert (a[0], b[0]) == (2, 4)
            rows.append((a[2], b[2]))
    pairs = [(u - x, v - y) for (x, y), (u, v) in combinations(rows, 2)]
    lo = max(Fraction(x - 1, y + 1) for x, y in pairs)
    hi = min(Fraction(x + 1, y - 1) for x, y in pairs if y > 1)
    return lo, hi


def obstruction(records, got):
    """Three real paths require service times that differ after identical suffixes."""
    local = defaultdict(list)
    for i, event in enumerate(records):
        local[event[0]].append(i)
    assert (len(local[2]), len(local[15])) == (456, 72)
    readings = []
    for start, stop in ((257, 44), (335, 53), (372, 61)):
        i, end = local[2][start - 1], local[15][stop - 1]
        left = records[i][2]
        route, waits = [2], 0
        context = None
        while i != end:
            home, entry, _, op, ticket, _ = records[i]
            if op < 3:
                i = got[ticket]
                route.append(records[i][0])
            else:
                if home == 1:
                    assert op == 5 and records[i + 1][3] == 1
                    prev = local[home][entry - 13:entry - 1:2]
                    context = tuple(records[j][3] - 3 for j in prev)
                else:
                    waits += 1
                i += 1
                assert records[i][0] == home and records[i][3] < 3
        assert route == [2, 1, 4, 15]
        readings.append((left, records[i][2], waits, context))
    a, b, c = readings
    assert a[3] == c[3] != b[3] and a[3][1:] == b[3][1:]
    assert a[2] + c[2] == 2 * b[2]
    # Open upper ends of the windows give a strict lower bound.
    assert (a[1] + c[1] - 2 * b[1] - 2) * Fraction(7, 3) == (
        a[0] + c[0] - 2 * b[0] + 2
    ) * Fraction(7, 19)
    return readings


def solve(edges):
    """Raise deficient dates. Check the returned assignment by substitution."""
    n = len(edges)
    dates = [0] * n
    pending = deque(range(n))
    active = set(pending)
    depth = [0] * n
    while pending:
        i = pending.popleft()
        active.remove(i)
        for j, gap in edges[i]:
            candidate = dates[i] + gap
            if dates[j] >= candidate:
                continue
            dates[j] = candidate
            depth[j] = depth[i] + 1
            if depth[j] >= n:
                raise ValueError("Inconsistent timestamp constraints")
            if j not in active:
                pending.append(j)
                active.add(j)
    assert all(dates[j] - dates[i] >= w for i, row in enumerate(edges) for j, w in row)
    return dates


def witness(records, sent, got):
    """Supply positive dates for all 16 clocks, including their repeat boundary."""
    arms = defaultdict(list)
    for i, r in enumerate(records):
        arms[r[0]].append(i)
    assert len(arms) == 16 and len(records) == 2976 and len(sent) == 1488
    edges = [[] for _ in range(len(records) + len(arms))]

    def equal(i, j, delta):
        edges[i].append((j, delta))
        edges[j].append((i, -delta))

    for t, i in sent.items():
        equal(i, got[t], HOP)
    for origin, (home, events) in enumerate(arms.items(), len(records)):
        unit, remainder = divmod(PERIOD, records[events[-1]][2])
        assert remainder == 0
        edges[events[-1]].append((events[0], 1 - PERIOD))
        payers = []
        for j, i in enumerate(events):
            if j:
                edges[events[j - 1]].append((i, 1))
            _, _, credit, op, ticket, _ = records[i]
            edges[origin].append((i, credit * unit))
            edges[i].append((origin, 1 - (credit + 1) * unit))
            if op < 3 or home not in INSIDE:
                continue
            wait = WAIT
            if home == 1 and ticket[0] == 2 and records[i + 1][3] == 1:
                if len(payers) >= 6 and payers[-6] == 6:
                    wait = {6: 13224, 2: 2736}.get(payers[-3], WAIT)
            equal(i, i + 1, wait)
            payers.append(ticket[0])

    dates = solve(edges)
    # Recheck the fitted durations and clock phases directly from local slots.
    for home, events in arms.items():
        unit = PERIOD // records[events[-1]][2]
        offsets = [dates[i] - records[i][2] * unit for i in events]
        assert max(offsets) - min(offsets) < unit
        assert dates[events[-1]] < dates[events[0]] + PERIOD
        assert all(dates[i] < dates[j] for i, j in zip(events, events[1:]))
        if home in INSIDE:
            for j in range(0, len(events), 2):
                i = events[j]
                wait = WAIT
                if home == 1 and j >= 12 and records[i][3] == 5 and records[i + 1][3] == 1:
                    pair = (records[events[j - 12]][3], records[events[j - 6]][3])
                    wait = {(3, 3): 13224, (3, 5): 2736}.get(pair, WAIT)
                assert dates[i + 1] - dates[i] == wait
    assert all(dates[got[t]] - dates[i] == HOP for t, i in sent.items())


def check(original, further, unpack):
    counts = Counter()
    ratios = defaultdict(Counter)
    assert set(original) == {f"{s}/{m}" for s in (1501, 1502) for m in range(16)}
    assert set(further) == {f"{s}/{m}" for s in (1499, 1500, 1503, 1504) for m in range(16)}
    for stage, cases in (("design", original), ("additional", further)):
        for name, row in cases.items():
            records, sent, got = unpack(row.get("alternate", row))
            a, b = spans(records, sent, got)
            if name == "1501/8":
                triple = obstruction(records, got)
            grant_at_six = int(name.split("/")[1]) < 8
            ratios[stage]["correct" if (a < b) == grant_at_six else "wrong"] += 1
            if stage == "design":
                assert (a, b) == ((Fraction(26, 11), Fraction(160, 67)) if grant_at_six
                                  else (Fraction(41, 17), Fraction(16, 7)))
            witness(records, sent, got)
            counts[stage] += 1
    return dict(compatible=dict(counts), sourceTest=dict(ratios), threePaths=triple)
