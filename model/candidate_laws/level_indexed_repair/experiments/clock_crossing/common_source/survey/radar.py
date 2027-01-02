"""What reached each listener? Compute from tickets, with no simulator times."""

from collections import defaultdict, deque
from itertools import groupby


def columns(data, words):
    """For each receipt record the most recent payer credit and local issue count."""
    received = []
    offers = defaultdict(list)
    for u, w in enumerate(words):
        row = []
        sent = 0
        for code in w:
            x = code % 8
            if x < 3:
                v = data["graph"][u][x]
                if v < len(words):
                    offers[u, v].append(len(row))
                sent += 1
            else:
                row.append((data["intake"][u][x-3], sent))
        received.append(row)
    arrows = defaultdict(list)
    needs = {}
    counts = defaultdict(int)
    issues = []
    for u, row in enumerate(received):
        issues.append([0]+[k for _, k in row])
        for c, (v, _) in enumerate(row, 1):
            credit = offers[v, u][counts[v, u]]
            counts[v, u] += 1
            needs[u, c] = int(c > 1)+int(credit > 0)
            if c > 1:
                arrows[u, c-1].append((u, c))
            if credit:
                arrows[v, credit].append((u, c))
    assert all(len(line) == counts[key] for key, line in offers.items())
    # Column zero in each book is a sentinel at the local purchase cut.
    result = [[[0]*len(words) for _ in range(len(row)+1)] for row in received]
    process = deque(node for node, n in needs.items() if not n)
    while process:
        u, c = process.popleft()
        here = result[u][c]
        here[u] = c
        for v, k in arrows[u, c]:
            into = result[v][k]
            for i, x in enumerate(here):
                if x > into[i]:
                    into[i] = x
            needs[v, k] -= 1
            if not needs[v, k]:
                process.append((v, k))
    assert not any(needs.values())
    return issues, result


def compare_marks(pair, reading, cuts, reports):
    """Compare the two registered columns to the full ticket reconstruction."""
    assert [cuts[i] for i in pair] == reading["cuts"]
    size = 0
    for u, v, line in zip(pair, pair[::-1], reading["columns"], strict=True):
        relative = [max(0, k-cuts[v]) for k in line]
        assert relative == [row[v] for row in reports[u][1:]]
        size += len(line)
    return size


def group_ends(issued):
    """Index by receipt. Equal issue counts identify one local group."""
    result = [0]
    for _, run in groupby(issued[1:]):
        n = len(list(run))
        result.extend([len(result)-1+n]*n)
    return result


def first(reports, sender, mark):
    return next((j for j, r in enumerate(reports) if r[sender] >= mark), None)


def measure(words, prediction, issues, reports):
    """Score only the fixed first three marks. Never drop a missed report."""
    ends = [group_ends(row) for row in issues]
    degrees = list(map(len, prediction["graph"]))
    for u, distances in enumerate(prediction["distance"]):
        starts = int(words[u][0] % 8 < 3)
        for v, d in enumerate(distances):
            if u == v:
                continue
            for j in (1, 2, 3):
                mark = j*degrees[u]
                arrival = first(reports[v], u, mark)
                reply = first(reports[u], v, arrival) if arrival else None
                forecast = (j+(d+starts)//2)*degrees[v]
                target = (j+d)*degrees[u]
                leg = bool(arrival and forecast-degrees[v] < arrival <= forecast)
                back = bool(reply and target-degrees[u] < reply <= target)
                close = bool(reply and ends[u][reply] == target)
                gap = issues[u][reply]-issues[u][mark] if reply else None
                yield (u, v, j), (arrival, reply, gap), (leg, back, close, gap == 3*d)


def streak(word):
    """Count complete three-issue runs before the first short one."""
    n = 0
    for out, chunk in groupby(word, key=lambda x: x % 8 < 3):
        if out:
            if len(list(chunk)) != 3:
                break
            n += 1
    return n
