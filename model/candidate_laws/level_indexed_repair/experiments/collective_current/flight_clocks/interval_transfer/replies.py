"""What reaches the missing reader, given what its neighbours heard back?"""

from itertools import combinations, pairwise


def outgoing(early, cut, rows, h):
    # The first issue identifies the starting door. The intervening
    # issue counts are measured at the cut. The order thereafter is cyclic.
    first = next(b % 8 for b in bytes.fromhex(early["words"]) if b % 8 < 3)
    start = (first + sum(cut)) % 3
    keys = [key for key in rows.receipts if key[0] == h]

    def index(ticket):
        _, door, n = ticket
        return 3 * (n - cut[door] - 1) + (door - start) % 3

    assert sorted(map(index, keys)) == list(range(len(keys)))
    return [rows.receipts[k].mark for k in sorted(keys, key=index)]


def reconcile(h, early, sent, rows, clock, admitted):
    """Match arrivals to exits by rank, without attributing individual units."""
    incoming = {k: x.mark for k, x in rows.issues.items() if rows.contacts[k] == h}
    target = early[str(h)]
    exits = outgoing(target, sent[str(h)], rows, h)
    assert len(exits) == len(incoming)
    assert all(rows.issues[k].immediate for k in incoming)
    assert all((h, i) in admitted and (i, h) in admitted for i in target["near"])
    priority = {p: i for i, p in enumerate(target["priority"])}
    pairs = {
        (a, b): set() for a, b in combinations(sorted(incoming), 2) if a[0] != b[0]
    }

    def assign(graph, remaining, previous=None):
        pos = len(exits) - len(remaining)
        if not remaining:
            for (a, b), answers in pairs.items():
                x, y = incoming[a], incoming[b]
                lo = clock.minimum(graph, x, y)
                rev = clock.minimum(graph, y, x)
                if lo is None or lo < 0:
                    answers.add(-1)
                if rev is None or rev < 0:
                    answers.add(1)
                if (lo is None or lo <= 0) and (rev is None or rev <= 0):
                    answers.add(0)
            return 1
        count = 0
        for ticket in sorted(remaining):
            x = incoming[ticket]
            y = exits[pos]
            g = graph.copy()
            clock.impose(g, x, y, 2)
            clock.impose(g, y, x, -2)
            if pos and priority[ticket[0]] <= priority[previous[0]]:
                # A repeated door or a priority inversion requires a new intake.
                clock.impose(g, exits[pos - 1], y, 2)
            if clock.close(g):
                count += assign(g, remaining - {ticket}, ticket)
        return count

    base = clock.bounded.copy()
    for x, y in pairwise(exits):
        clock.impose(base, x, y, 0)
    count = assign(base, set(incoming))
    assert count > 0 and all(pairs.values())
    return pairs
