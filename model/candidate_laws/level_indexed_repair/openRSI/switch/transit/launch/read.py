"""Check the two orders of a pair of replies and compare paths between intakes."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

EXT = (
    Path(__file__).resolve().parents[4] / "experiments/tidal_shape/reply_area/extension"
)
R = run_path(str(EXT / "read.py"))
U, B, W, D, E = range(5)
# At each priority a common flight of 15. Handling after a receipt is 6
# unless the physical site is listed here.
HANDLING = (
    {
        33: 24,
        96: 10,
        129: 38,
        4: 42,
        5: 36,
        27: 48,
        10: 18,
        23: 30,
        14: 18,
        138: 24,
        179: 30,
        224: 18,
    },
    {7: 24, 0: 24, 33: 18, 3: 24, 138: 18, 51: 24, 30: 18, 103: 30},
)
PANEL = (5, 0, 3, 10)
# At each attachment keep prices common across both priorities.
TRANSFER = {23: (5, (10, 2, 2, 6, 10)), 14: (3, (2, 12, 6, 2, 16))}


def match(row, tapes):
    """One-based entries. Link payments by ordinal on each directed contact."""
    doors, inlets, _ = R["contacts"](row)
    orders, receipts = defaultdict(list), defaultdict(list)
    events = {}
    for i, s in enumerate(tapes):
        for j, x in enumerate(bytes.fromhex(s), 1):
            if x < 3:
                v = doors[i][x]
                if v != 5:
                    orders[i, v].append((i, j))
            else:
                v = inlets[i][x - 3]
                receipts[v, i].append((i, j))
            events[i, j] = x >= 3, v
    assert orders.keys() == receipts.keys()
    links = {s: t for k in orders for s, t in zip(orders[k], receipts[k], strict=True)}
    return events, links


def next_event(p, step=1):
    return p[0], p[1] + step


def replies(events, links):
    """Find isolated direct replies, independent of their order on return."""

    def is_receipt(p):
        return events.get(p, (False, None))[0]

    turns = defaultdict(list)
    for (i, j), p in links.items():
        q = next_event(p)
        if events.get(q) != (False, i) or is_receipt(next_event(p, -1)):
            continue
        if next_event(q) in events and not is_receipt(next_event(q)):
            continue
        turns[i].append((j, p[0], links[q][1], p[1]))
    result = {}
    for i, seq in turns.items():
        for a, x, u, p in seq:
            for b, y, v, q in seq:
                if x == y or a >= b or abs(u - v) != 1:
                    continue
                group = tuple(events[i, h] for h in range(a, b + 1))
                if not any(flag for flag, _ in group):
                    result[i, a, b, x, y, group] = (u, v, p, q)
    return result


def dates(events, links, flight, handling, gap):
    """Difference constraints. Zero gap allows ties within one kind of entry."""
    edges = defaultdict(list)

    def exact(p, q, d):
        edges[p].append((q, d))
        edges[q].append((p, -d))

    for s, t in links.items():
        exact(s, t, flight)
    for p, (receipt, _) in events.items():
        q = next_event(p)
        if q not in events:
            continue
        after = events[q][0]
        if receipt and not after:
            exact(p, q, handling[p[0]])
        elif not gap and (
            receipt
            or (
                not after
                and p[1] > 1
                and any(events.get(next_event(p, -k), (False, None))[0] for k in (1, 2))
            )
        ):
            # Same intake, or both launches within the first service.
            exact(p, q, 0)
        else:
            edges[p].append((q, gap or int(receipt != after)))
    # Process the next local entries promptly and stop at a positive cycle.
    todo = deque(events)
    pending = set(events)
    limit = max(flight, *handling, gap) * len(events)
    times = dict.fromkeys(events, 0)
    while todo:
        p = todo.popleft()
        pending.remove(p)
        for q, delay in edges[p]:
            if times[q] < times[p] + delay:
                times[q] = times[p] + delay
                assert times[q] <= limit
                if q not in pending:
                    todo.appendleft(q)
                    pending.add(q)
    assert all(times[q] >= times[p] + d for p, arcs in edges.items() for q, d in arcs)
    return times


def shift(events, links, times, handling, sites):
    """Move 0–3 issues earlier across all placements, preserving every receipt."""
    moved = {s for s, t in links.items() if {sites[s[0]], sites[t[0]]} == {0, 3}}
    shifted = {s: d - int(s in moved) for s, d in times.items()}
    for p, (receipt, _) in events.items():
        if receipt:
            assert times[p] == shifted[p]
        q = next_event(p)
        if q in events:
            assert shifted[p] < shifted[q]
            if receipt and not events[q][0]:
                assert shifted[q] - shifted[p] == handling[p[0]] - int(q in moved)
    assert all(
        shifted[t] - shifted[s] == 15 + int(s in moved) for s, t in links.items()
    )


def intakes(events, links, weak):
    """Close each receipt run. Follow at most three issues after that close."""
    closes = {}
    first = {}
    for p, (receipt, _) in events.items():
        if not receipt:
            continue
        end = p
        while events.get(next_event(end), (False, None))[0]:
            end = next_event(end)
        closes[p] = end
        if p != end:
            continue
        for h in range(1, 4):
            q = next_event(p, h)
            if q not in events or events[q][0]:
                break
            if q in links:
                first[q] = p
    # Change just the middle bond and the bond to E. Every closed walk
    # in the observed comparisons admits this change.
    graph = defaultdict(list)
    for s, p in first.items():
        q = closes[links[s]]
        assert weak[q] - weak[p] == 2
        change = int({p[0], q[0]} == {B, W} or E in (p[0], q[0]))
        graph[p].append((q, change))
        graph[q].append((p, -change))
    offset = {}
    for start in graph:
        if start in offset:
            continue
        offset[start] = 0
        stack = [start]
        while stack:
            p = stack.pop()
            for q, h in graph[p]:
                if q not in offset:
                    offset[q] = offset[p] + h
                    stack.append(q)
                assert offset[q] == offset[p] + h
    for scale in (-1, 0, 1):
        strict = {}
        for p, (receipt, _) in events.items():
            q = closes.get(p, p)
            perturb = scale * offset.get(q, 0) + p[1] - q[1] if receipt else p[1]
            strict[p] = 10000 * weak[p] + perturb
        assert all(
            strict[p] < strict[next_event(p)] for p in events if next_event(p) in events
        )
        assert all(strict[s] < strict[t] for s, t in links.items())
        for p, arcs in graph.items():
            for q, h in arcs:
                if weak[q] > weak[p]:
                    assert strict[q] - strict[p] == 20000 + scale * h
    # Only use arrivals closing their intake for the launch test.
    groups = defaultdict(list)
    for s, p in first.items():
        if links[s] == closes[links[s]]:
            groups[p].append((s, links[s]))
    orders = []
    for (i, c), group in groups.items():
        if len(group) == 2:
            ((_, j), (x, u)), ((_, k), (y, v)) = sorted(group)
            orders.append((i, x, y, c, j, k, u, v))
    arcs = {(p, closes[links[s]]) for s, p in first.items()}
    return arcs, orders


def panel_paths(attachment, buyer, arcs):
    def path(*steps):
        assert all(pair in arcs for pair in zip(steps, steps[1:]))

    if attachment == 23 and buyer == W:
        path((W, 11), (B, 7), (U, 3), (B, 10), (W, 19))
        path((W, 11), (D, 7), (E, 3), (D, 10), (W, 19))
    if attachment == 23 and buyer == D:
        path((D, 26), (W, 15), (B, 5), (W, 18))
        path((D, 26), (E, 15), (D, 30), (W, 18))
    if attachment == 14 and buyer == W:
        path((W, 34), (B, 21), (U, 9), (B, 24))
        path((W, 34), (D, 19), (W, 38), (B, 24))


def main():
    R["check"]()
    data = decompress((EXT / "books.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "e6e0724d2d59501e392aeccaa7b3147fb6f6b6b7539b1f7007ffdd76fa326b75"
    )
    plans = defaultdict(dict)
    reversals = defaultdict(set)
    entries = 0
    for row in json.loads(data):
        sites = tuple(row["sites"])
        if len(sites) != 5:
            continue
        priority = row["priority"]
        handling = [HANDLING[priority].get(i, 6) for i in sites]
        cases = [(0, None, row["prime"])]
        for n, name in [(144, "full"), (143, "short")]:
            cases.extend((n, i, s) for i, s in enumerate(row[name]))
        for dose, buyer, tapes in cases:
            events, links = match(row, tapes)
            entries += len(events)
            strict = dates(events, links, 15, handling, 6)
            shift(events, links, strict, handling, sites)
            weak = dates(events, links, 1, [1] * 5, 0)
            arcs, orders = intakes(events, links, weak)
            if sites[:4] == PANEL:
                f, h = TRANSFER[sites[E]]
                dates(events, links, f, h, 2)
                panel_paths(sites[E], buyer, arcs)
            if not dose:
                continue
            selected = replies(events, links)
            plans[sites, dose, buyer][priority] = selected
            for (i, j, k, x, y, _), (u, v, p, q) in selected.items():
                if u > v:
                    assert weak[i, j] == weak[i, k] and weak[i, u] == weak[i, v]
            if sites[:4] == PANEL and buyer == W:
                opposites = [
                    (j, k, x, y, u, v, p, q)
                    for (i, j, k, x, y, _), (u, v, p, q) in selected.items()
                    if i == W and u > v
                ]
                if sites[E] == 23 and not priority:
                    assert (7, 8, D, B, 11, 10, 5, 5) in opposites and len(
                        opposites
                    ) == 15
                if sites[E] == 14 and priority:
                    assert (1, 3, B, D, 5, 4, 1, 1) in opposites and len(opposites) == 3
            order = Counter()
            for i, x, y, *_ in orders:
                order[i, x, y] += 1
            for (i, x, y), n in order.items():
                reversals[sites, priority, dose, i].add((x, y))
            if sites == (7, 0, 33, 96, 4) and priority:
                if buyer == B:
                    assert (B, U, W, 7, 8, 10, 5, 5) in orders
                if buyer == W:
                    assert (B, W, U, 30, 31, 32, 52, 13) in orders
    assert entries == 103728
    assert len(plans) == 96
    swaps = Counter()
    seen = Counter()
    for (sites, dose, buyer), pair in plans.items():
        x, y = pair[False], pair[True]
        for key in x.keys() & y.keys():
            a, b, p, q = x[key]
            c, d, u, v = y[key]
            if (a - b) * (c - d) < 0:
                assert (a, b, p, q) == (d, c, u, v)
                i, j, k, *_ = key
                swaps[dose, i, k - j] += 1
                seen[sites, dose] += 1
    assert len(seen) == 24
    for dose in (144, 143):
        assert [[swaps[dose, i, g] for g in (1, 2)] for i in (U, B, W, D)] == [
            [12, 13],
            [29, 6],
            [38, 16],
            [24, 9],
        ]
        opposite = {
            (sites, rev, i)
            for (sites, rev, n, i), s in reversals.items()
            if n == dose and len(s) == 2
        }
        assert opposite == {
            ((7, 0, 33, 96, 4), True, B),
            ((138, 107, 76, 51, 103), False, W),
            ((138, 107, 76, 51, 30), True, W),
            ((138, 107, 76, 51, 103), True, W),
        }
    print(
        entries,
        "entries. 147 clean reply swaps per dose. Strict dates, ties and intake comparisons verified.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
