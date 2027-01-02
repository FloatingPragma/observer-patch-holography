"""A competing flat account driven by arrivals and local retries."""

from collections import Counter, defaultdict

# Triangular coordinates. The two axes meet at 60 degrees.
PLACE = {
    19: (0, -1),
    8: (0, 0),
    21: (1, 0),
    38: (1, 1),
    23: (0, 2),
    10: (-1, 2),
    3: (-1, 1),
    40: (0, 3),
}


def distance2(u, v):
    x, y = (a - b for a, b in zip(PLACE[u], PLACE[v], strict=True))
    return x * x + x * y + y * y


def replay(spec, ports, pr, j, marked, arm):
    """Compare local appointments in a possible reconstruction. One hop costs 1."""
    sites = tuple(spec["preparation"]["contacts"])
    assert all(distance2(u, v) == 1 for u in sites for v in ports[u] if v != 42)
    hands = dict(zip(sites, spec["preparation"]["initial_hands"], strict=True))
    if j:
        u = sites[(j - 1) // 2]
        hands[u] = (hands[u] + (j - 1) % 2 + 1) % 3
    order = {u: sorted([v for v in ports[u] if v != 42], reverse=pr) for u in sites}
    rank = {u: k for k, u in enumerate(sorted(sites, reverse=pr))}
    labels = dict.fromkeys(sites, 0)
    if marked:
        labels.update({19: 1, 40: 2})
    receipts = defaultdict(list)
    last = defaultdict(lambda: -1)
    ready = Counter()
    archive = []
    first = 0
    start = 0

    for payer in spec["purchases"].get(arm, [None] * 6):
        # The unmeasured gaps after clearance may be arbitrarily long.
        words = {u: bytearray() for u in sites}
        arrivals = defaultdict(list)
        wake = defaultdict(set)
        if payer is None:
            ready.update({10: 52, 3: 52})
            wake[start].add(10 if first == 0 else 3)
            wake[start + 2].add(3 if first == 0 else 10)
        else:
            ready[payer] += 104
            wake[start].add(payer)
        while wake or arrivals:
            t = min((*wake, *arrivals))
            for v, u, mask, issued in sorted(arrivals.pop(t, []), key=lambda e: e[3]):
                # Strict refinement in hundredths. Reception is prompt.
                reading = issued + 100
                assert reading // 100 == t and last[v] < reading
                last[v] = reading
                labels[v] |= mask
                ready[v] += 1
                receipts[v].append(reading)
                words[v].append((mask << 3) + 3 + order[v].index(u))
                wake[t + 1].add(v)
            for u in wake.pop(t, set()):
                assert ready[u] > 0
                first = 1 - u % 2
                for step in range(min(3, ready[u])):
                    issue = t * 100 + 3 * rank[u] + step + 1
                    assert last[u] < issue
                    last[u] = issue
                    slot = hands[u]
                    hands[u] = (slot + 1) % 3
                    ready[u] -= 1
                    words[u].append((labels[u] << 3) + slot)
                    dest = ports[u][slot]
                    if dest != 42:
                        arrivals[t + 1].append((dest, u, labels[u], issue))
                if ready[u]:
                    wake[t + 4].add(u)
        assert not +ready
        start = t + 16
        archive.append([words[u].hex() for u in sites])
    return archive, receipts
