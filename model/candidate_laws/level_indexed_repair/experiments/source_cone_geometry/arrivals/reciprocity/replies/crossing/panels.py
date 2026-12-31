"""Calibrate separate local return periods and predict meetings of their payments."""

from collections import defaultdict, deque
from itertools import groupby

PANELS = ((387, 390, 516, 385, 519), (397, 530, 398, 535, 393),
          (415, 410, 412, 405, 403))


def redact(raw):
    """Expose just first paid side, incoming slots and the number of issues per block."""
    first = None
    blocks = []
    for got, group in groupby(bytes.fromhex(raw), lambda v: v % 8 >= 3):
        part = [v % 8 for v in group]
        if got:
            blocks.append((tuple(v-3 for v in part), 0))
        else:
            if first is None:
                first = part[0]
            if not blocks:
                blocks.append(((), 0))
            slots, _ = blocks[-1]
            blocks[-1] = (slots, len(part))
    return first, blocks


def tickets(near, priority, view):
    """Each issue ticket is indexed by the payee and the ordinal on that contact."""
    hand, blocks = view
    sent = defaultdict(int)
    received = defaultdict(int)
    paid, got, doors = {}, {}, []
    i = 0
    for intake, count in blocks:
        i += bool(intake)
        for slot in intake:
            u = priority[slot]
            received[u] += 1
            got[u, received[u]] = i
        for j in range(count):
            v = near[hand]
            sent[v] += 1
            # Retain the ordinal even when there is no immediate dispatch.
            paid[v, sent[v]] = i if i and j < 3 else None
            doors.append(hand)
            hand = (hand+1) % 3
    return paid, got, doors


def network(panel, signals):
    """Infer the increment from local calibration tickets, without a service index."""
    root = panel[0]
    arcs = defaultdict(list)
    for u in panel:
        paid = signals[u][0]
        for (v, k), i in paid.items():
            if v in panel and i is not None:
                j = signals[v][1].get((u, k))
                if j is not None:
                    arcs[u, v].append((i, j))
    # Every edge must be covered by two returns in each direction.
    for i, v in enumerate(panel[1:]):
        u = root if i < 2 else panel[i-1]
        a, b = arcs[u, v][:2], arcs[v, u][:2]
        if sorted([a, b]) != [[(1, 1), (2, 2)], [(1, 2), (2, 3)]]:
            return None
    assert len(arcs) == 2*(len(panel)-1)
    launches = {k: i for (v, k), i in signals[root][0].items() if v == 408}
    if launches.get(1) != 1 or launches.get(2) != 2:
        return None
    return arcs, launches


def date(panel, signals, forward):
    result = network(panel, signals)
    if result is None:
        return None
    arcs, launches = result
    paths = defaultdict(list)
    for (u, v), transfers in arcs.items():
        advance = transfers[0][1]-1
        for i, j in transfers:
            paths[u, i].append(((v, j), advance))
            if not forward:
                paths[v, j].append(((u, i), -advance))
    root = panel[0]
    start = (root, 1)
    labels = {start: 0}
    steps = {start: 0}
    queue = deque([start])
    while queue:
        node = queue.popleft()
        for other, delta in paths[node]:
            expect = labels[node]+delta
            if other not in labels:
                labels[other] = expect
                steps[other] = steps[node]+1
                queue.append(other)
            assert labels[other] == expect
    assert all(labels[h, 2] == 1 for h in panel)
    dated = {k: labels[root, i] for k, i in launches.items()
             if (root, i) in labels}
    assert list(dated.values()) == sorted(set(dated.values()))
    return dated, max(steps[root, launches[k]] for k in dated)


def combine(dates, first):
    """No later receiver words. Stop before the first hole on any branch."""
    if len(first) != 2 or first[0] != first[1] or set(first[0]) != set(dates):
        return None
    if any(v is None for v in dates.values()):
        return None
    timeline = defaultdict(list)
    horizons = []
    for h in first[0]:
        table, _ = dates[h]
        k = 1
        while k in table:
            timeline[table[k]].append(h)
            k += 1
        horizons.append(table[k-1])
    return [tuple(timeline[i]) for i in sorted(timeline) if i <= min(horizons)]
