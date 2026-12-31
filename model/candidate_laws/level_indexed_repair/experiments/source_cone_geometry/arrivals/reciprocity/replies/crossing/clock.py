"""Bounds from two rings of unmarked contacts. No detector books or service dates."""

from bisect import bisect_right
from collections import Counter, defaultdict
from itertools import groupby

WEIGHTS = {275: 1, 524: 3, 537: 8, 542: 21, 541: 55}
FEED = {284: 275, 527: 524, 514: 537, 539: 542, 516: 541, 530: 541}
SIDES = {284: (261, 287), 527: (522, 520), 514: (519, 261),
         539: (532, 522), 516: (387, 519), 530: (397, 535)}
EXCLUDED = WEIGHTS.keys() | FEED.keys()
SCALE = 144


def groups(u, page):
    """Emit one incoming group and its following issue triples in local order."""
    near, order, tape = page
    sent, heard = Counter(), Counter()
    n = 0
    intake = []
    for incoming, block in groupby(tape, lambda op: op >= 3):
        if incoming:
            n += 1
            intake = []
            for op in block:
                v = order[op-3]
                heard[v] += 1
                intake.append((v, u, heard[v]))
            assert len({x[0] for x in intake}) == len(intake)
        else:
            issues = []
            for door in block:
                v = near[door]
                sent[v] += 1
                issues.append((u, v, sent[v]))
            assert len(issues) <= 6
            yield n, intake, issues


def schedule(panel):
    """Only exterior books. The labels serve solely to match intake appointments."""
    assert not (EXCLUDED & panel.keys())
    receipts, offers, references = {}, {}, {}
    streams = defaultdict(list)
    calls = {}
    for u, page in panel.items():
        for i, got, paid in groups(u, page):
            vertex = (u, i)
            for ticket in got:
                receipts[ticket] = vertex
                v = ticket[0]
                if v in FEED:
                    streams[v, u].append(vertex)
            if not i:
                continue
            for j, ticket in enumerate(paid):
                if ticket[1] in panel:
                    offers[ticket] = vertex, 1 + 2*(j//3)
            if u in (387, 397):
                for start in range(0, len(paid), 3):
                    batch = {t[1]: t for t in paid[start:start+3]}
                    v = 516 if u == 387 else 530
                    if 408 in batch and v in batch:
                        references[batch[408]] = batch[v]

    for ticket, target in references.items():
        _, i = receipts[ticket]
        if i <= 300:
            calls.setdefault(i, {})[target[1]] = target

    graph = defaultdict(list)
    for ticket, (h, gap) in offers.items():
        v = receipts[ticket]
        graph[h].append((v, gap))
        graph[v].append((h, -gap))
    label = {}
    for i in sorted(calls):
        root = (408, i)
        if len(calls[i]) != 2 or root in label:
            continue
        label[root] = (i, 0)
        stack = [root]
        while stack:
            a = stack.pop()
            for b, step in graph[a]:
                expected = (i, label[a][1]+step)
                if b not in label:
                    label[b] = expected
                    stack.append(b)
                assert label[b] == expected
    index = defaultdict(list)
    for (v, p), nodes in streams.items():
        for n, vertex in enumerate(nodes, 1):
            if vertex in label:
                block, z = label[vertex]
                series = index[v, p, block]
                assert not series or series[-1][0] < z
                series.append((z, n))

    for i, targets in sorted(calls.items()):
        if len(targets) != 2:
            continue
        block, z = label[408, i]
        brackets = {}
        for u, sides in SIDES.items():
            stop = z - (2 if u%2 else 1)
            for v in sides:
                dates = index[u, v, block]
                j = bisect_right(dates, (stop, float("inf")))
                if 0 < j < len(dates):
                    brackets[u, v] = dates[j-1][1], dates[j][1]-1
        yield i, targets, brackets


def port_counts(brackets, roster, calibration):
    """Bound each hidden feed count from its two outside destinations."""
    feeds = {}
    for u, sides in SIDES.items():
        a, b = [brackets[u, v] for v in sides]
        if calibration is None:
            feeds[u] = max(0, max(a[0], b[0])-1), min(a[1], b[1])+1
        else:
            order = roster[u]
            first = calibration[u]
            q, r, s = [(order.index(v)-first) % 3 + 1 for v in (*sides, FEED[u])]
            lo = max(q+3*(a[0]-1), r+3*(b[0]-1))
            hi = min(q+3*a[1]-1, r+3*b[1]-1)
            assert lo <= hi
            feeds[u] = (lo+3-s)//3, (hi+3-s)//3
        assert feeds[u][0] <= feeds[u][1]
    return feeds


def bounds(i, feeds, roster, calibration, detector):
    """Map available external inputs to an inclusive interval for 541's count."""
    initial = 3*sum(WEIGHTS.values())
    low = high = initial
    spread = 0
    for u, w in WEIGHTS.items():
        correction = [0]
        for v in roster[u]:
            weight = WEIGHTS.get(v, SCALE if v == detector else 0)
            correction.append(correction[-1]+w-weight)
        assert correction.pop() == 0
        spread += max(correction)-min(correction)
        low += (min(correction) if calibration is None else correction[calibration[u]]) - max(correction)
        high += (max(correction) if calibration is None else correction[calibration[u]]) - min(correction)
    assert spread == SCALE-1
    for v, u in FEED.items():
        low += feeds[v][0]*WEIGHTS[u]
        high += feeds[v][1]*WEIGHTS[u]

    # At least i distinct intakes at 408, and at most one per payer in each.
    visits = max(i, *(a for a, _ in feeds.values()))
    reserve = 0
    for h in (275, 537, 541):
        outside = [v for v in feeds if FEED[v] == h]
        income = sum(min(visits, feeds[v][1]) for v in outside)
        degree = sum(v in WEIGHTS for v in roster[h])
        missed = (3-degree)*visits-income
        reserve += WEIGHTS[h]*max(0, 3-missed)
    low -= reserve + 2*(WEIGHTS[524]+WEIGHTS[542])
    return max(0, -(-low//SCALE)), high//SCALE, reserve
