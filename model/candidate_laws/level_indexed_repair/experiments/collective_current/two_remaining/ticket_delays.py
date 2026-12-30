"""Identify intervals by closing equalities among directed ticket delays."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
books = run_path(str(HERE / "ticket_books.py"))
clock = run_path(str(HERE.parent / "flight_clocks/contact_clocks/widths/clocks.py"))


def ticket_key(nodes, a, b, widths=False):
    x, y = nodes[a][1], nodes[b][1]
    if widths:
        x, y = len(x), len(y)
    return (a[0], x), (b[0], y)


class Classes:
    def __init__(self, size):
        self.parents = [-1] * size

    def root(self, i):
        p = self.parents
        while p[i] >= 0:
            if p[p[i]] >= 0:
                p[i] = p[p[i]]
            i = p[i]
        return i

    def join(self, i, j):
        a, b = self.root(i), self.root(j)
        if a == b:
            return False
        p = self.parents
        if p[a] > p[b]:
            a, b = b, a
        p[a] += p[b]
        p[b] = a
        return True


def occurrences(data, seeds, widths):
    """Match original tickets. No dates are shared between openings."""
    labels = defaultdict(list)
    size = 0
    for seed in seeds:
        sites = books["unpack"](data, seed)
        books["check"](sites)
        adj, nodes, _ = clock["graph"](sites)
        heights = clock["label"](adj)
        # Existence witness only. One common delay fits and respects local order.
        assert len({start for start, _ in heights.values()}) == 1
        assert all(heights[h, n - 1][1] < heights[h, n][1] for h, n in nodes if n > 1)
        ids = {x: j for j, x in enumerate(nodes, size)}
        size += len(ids)
        for u, edges in adj.items():
            for v, _, sign in edges:
                if sign > 0:
                    labels[ticket_key(nodes, u, v, widths)].append((ids[u], ids[v]))
        if seed == seeds[0]:
            a, b, c = (67, 1), (70, 1), (67, 2)
            assert nodes[a][1] == nodes[c][1]
            outward = ticket_key(nodes, a, b, widths)
            inward = ticket_key(nodes, b, c, widths)
            assert (ids[a], ids[b]) in labels[outward]
            assert (ids[b], ids[c]) in labels[inward]
    return labels, size, outward, inward


def calibrate(data, seeds, widths=False):
    labels, size, outward, inward = occurrences(data, seeds, widths)
    known, events = close(labels, size, outward, inward)
    if widths:
        assert len(seeds) == 1
        # For this opening retain also the equal residuals reached through
        # repeated, individually unknown delays. IDs follow book order.
        return [events.root(i) for i in range(size)]
    return known


def close(labels, size, outward, inward):
    # Choose endpoint offsets on a tree. The reciprocal fixes the scale.
    states = dict.fromkeys(state for edge in labels for state in edge)
    ids = {s: i for i, s in enumerate(states)}
    tree = Classes(len(ids))
    known = {inward}
    for a, b in [outward] + sorted(labels, key=lambda x: -len(labels[x])):
        if tree.join(ids[a], ids[b]):
            known.add((a, b))
    assert outward in known and len(known) == len(ids)
    events = Classes(size)
    for label in sorted(known):
        for i, j in labels.pop(label):
            events.join(i, j)

    # Every occurrence of a label has the same residual difference.
    # Equal starts force equal ends, and conversely. A loop fixes zero.
    changed = True
    while changed:
        changed = False
        for label, arcs in list(labels.items()):
            forward, backward = {}, {}
            for i, j in arcs:
                a, b = events.root(i), events.root(j)
                if a == b:
                    known.add(label)
                    for x, y in arcs:
                        events.join(x, y)
                    del labels[label]
                    changed = True
                    break
                if a in forward:
                    changed |= events.join(b, forward[a])
                if b in backward:
                    changed |= events.join(a, backward[b])
                forward[a] = b
                backward[b] = a
            else:
                # Duplicate equations can be removed after each pass.
                labels[label] = list(forward.items())
    print(size, "intakes,", len(ids), "endpoint types,",
          len(known), "calibrated,", len(labels), "unresolved")
    return known, events


def comparison(sites, known):
    """A signed contact count, with an independent origin for every component."""
    adj, nodes, arrivals = clock["graph"](sites)
    for u, edges in adj.items():
        def accepted(v, sign):
            a, b = (u, v) if sign > 0 else (v, u)
            return ticket_key(nodes, a, b) in known
        adj[u] = [(v, l, s) for v, l, s in edges if accepted(v, s)]
    return clock["label"](adj), nodes, arrivals


def compare(dates, nodes, a, b, widths=False):
    assert a[0] == b[0] and a[1] < b[1]
    (x, start), (y, end) = dates[a], dates[b]
    if ticket_key(nodes, a, b, widths)[0] != ticket_key(nodes, a, b, widths)[1]:
        return "payers"
    if x != y:
        return "path"
    assert end > start and (end - start) % 2 == 0
    return (end - start) // 2


def word(site, nodes, a, b):
    stream = bytes.fromhex(site[2])
    receipts = [j for j, x in enumerate(stream) if x & 7 >= 3]
    start = nodes[a][0] - len(nodes[a][1])
    return stream[receipts[start]:receipts[nodes[b][0] - 1] + 1]


def example(data, known, widths=False):
    sites = books["unpack"](data, 2942)
    if widths:
        adj, nodes, _ = clock["graph"](sites)
        heights = clock["label"](adj)
        dates = {u: (root, heights[u][1]) for u, root in zip(nodes, known, strict=True)}
    else:
        dates, nodes, _ = comparison(sites, known)
    out = {}
    for h, i, j in [(67, 1, 2), (67, 239, 241), (70, 250, 253), (76, 257, 260),
                    (106, 245, 248), (76, 179, 182), (76, 260, 263)]:
        a, b = (h, i), (h, j)
        result = compare(dates, nodes, a, b, widths)
        raw = word(sites[h], nodes, a, b)
        print(h, nodes[a], nodes[b], result, raw.hex())
        out[h, i] = result, raw
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = books["read"]()
    books["original"](data)
    for widths in (True, False):
        known = calibrate(data, [2942] if widths else books["TRAIN"], widths)
        example(data, known, widths)
