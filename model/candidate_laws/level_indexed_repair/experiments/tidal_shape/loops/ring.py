"""What a relay can accumulate between consecutive receipts at one station."""

from collections import defaultdict
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE / "network.py"))
RING = N["S"]["RING"]


def read(key):
    row = N["records"]()[N["S"][key]]
    books, receipts, parent = N["network"](row, "two")
    labels, counts, neighbours = {}, {}, {}
    for u, word in books.items():
        n = 0
        for i, (credit, _) in enumerate(word):
            n += credit
            if credit:
                labels[u, i] = u, n
                if i and word[i - 1][0]:
                    assert u not in neighbours
                    neighbours[u] = n - 1
        counts[u] = n
    edges = []
    for e in receipts.values():
        issue, _ = parent[e]
        previous, _ = parent[issue]
        edges.append((labels.get(previous, (issue[0], 0)), labels[e]))
    return counts, edges, neighbours


def verify(dates, edges, counts):
    assert all(len(v) == counts[u] + 1 for u, v in dates.items())
    assert all(dates[u][i] < dates[v][j] for (u, i), (v, j) in edges)
    spread = []
    for row in dates.values():
        gaps = [b - a for a, b in zip(row, row[1:])]
        if gaps:
            assert min(gaps) > 0
            spread.append(Q(max(gaps), min(gaps)))
    return max(spread)


def dates(counts, edges, scale, cap, margin):
    """Integer difference constraints. Check the proposed dates directly."""
    constraints = [(x, y, margin) for x, y in edges]
    result = {u: [0] * (n + 1) for u, n in counts.items()}
    for u, n in counts.items():
        low = scale[u]
        high = int(cap * low)
        for i in range(n):
            x, y = (u, i), (u, i + 1)
            constraints.extend([(x, y, low), (y, x, -high)])
    for _ in range(sum(map(len, result.values()))):
        changed = False
        for (u, i), (v, j), cost in constraints:
            t = result[u][i] + cost
            if result[v][j] < t:
                result[v][j] = t
                changed = True
        if not changed:
            break
    assert all(result[u][i] + w <= result[v][j] for (u, i), (v, j), w in constraints)
    return result


def six():
    counts, all_edges, _ = read("B")
    edges = [(x, y) for x, y in all_edges if x[0] in RING and y[0] in RING]
    assert len(edges) == 19
    for u, v in zip(RING, RING[1:] + RING[:1]):
        pair = {u: counts[u], v: counts[v]}
        links = [(x, y) for x, y in edges if x[0] in pair and y[0] in pair]
        dates(pair, links, {u: 1, v: 1}, 2, 0)
    route = [(27, 1), (12, 2), (5, 3), (5, 5), (12, 3), (12, 4),
             (27, 2), (27, 4), (12, 5), (5, 6)]
    for x, y in zip(route, route[1:]):
        assert (x, y) in edges or (x[0] == y[0] and x[1] < y[1])
    c = Q(732050808, 10**9)
    assert (1 + c)**2 > 3
    rows = {
        5: [-3, -2, -1, 0, 1, 2, 4 + c, 5 + c],
        12: [-2 - c, -c, 0, 2, 2 + c, 4 + c],
        27: [-1, 0, 2 + c, 3 + c, 4 + c],
        14: [-1, 0, 1, 3 + c, 4 + c, 5 + c],
        46: [c + Q(5, 2), c + 3, c + Q(7, 2)],
        31: [c + Q(5, 2), c + 3, c + Q(7, 2)],
    }
    dag = TopologicalSorter()
    for u, row in rows.items():
        for i in range(len(row) - 1):
            dag.add((u, i + 1), (u, i))
    for (u, i), (v, j) in edges:
        assert rows[u][i] <= rows[v][j]
        dag.add((v, j), (u, i))
    for k, (u, i) in enumerate(dag.static_order()):
        rows[u][i] += Q(k, 10**12)
    achieved = verify(rows, edges, counts)
    assert (achieved - 1)**2 > 3 and achieved < Q(273205081, 10**8)


def chains(counts, edges):
    """Prepare a scan between consecutive receipts. No gap from the cut."""
    graph = TopologicalSorter()
    steps = defaultdict(list)
    for u, n in counts.items():
        for i in range(1, n):
            steps[u, i].append(((u, i + 1), u))
    for x, y in edges:
        if x[1]:
            steps[x].append((y, None))
    for x, targets in steps.items():
        for y, _ in targets:
            graph.add(y, x)
    order = list(graph.static_order())
    pos = {e: k for k, e in enumerate(order)}

    def longest(weights):
        def span(u, i):
            start, end = (u, i), (u, i + 1)
            length = {start: 0}
            for x in order[pos[start]:pos[end]]:
                if x in length:
                    for y, name in steps[x]:
                        cost = length[x] + weights.get(name, 0)
                        length[y] = max(cost, length.get(y, 0))
            return length[end]

        return {u: max(span(u, i) for i in range(1, counts[u])) for u in weights}

    return longest


def lower(counts, edges, b, floor):
    scan = chains(counts, edges)
    unit = scan({u: 1 for u, n in counts.items() if n >= 2})
    assert max(unit.values()) == unit[7 if b else 129] == (8 if b else 9)
    homes = ((0, 5, 25, 27, 29) if b else
             (0, 3, 5, 8, 10, 12, 19, 21, 23, 25, 27, 38, 40, 42,
              44, 65, 67, 92, 94, 127, 129, 164, 209))
    weights = dict.fromkeys(homes, 1)
    for _ in range(48):
        weights = scan(weights)
    values = scan(weights)
    assert all(Q(values[u], w) > floor for u, w in weights.items())


def tie(counts, edges, pairs):
    def identify(e):
        u, i = e
        return u, i - int(u in pairs and i > pairs[u])

    sizes = {u: n - int(u in pairs) for u, n in counts.items()}
    return sizes, [(identify(x), identify(y)) for x, y in edges]


# Floors in sorted address order for strict witnesses to the upper bounds.
A = (
    1142630346, 24, 17, 888094106, 3, 901028270, 1, 1,
    754834478, 1, 993547333, 10, 863691054, 1, 3, 1,
    1211092421, 641570623, 3, 545302147, 1, 568461588, 734093134, 1,
    1, 10, 1, 641570619, 1, 545302143, 1, 945585647,
    623941543, 14, 1, 921183243, 736639675, 1, 921183247, 1225218905,
    1, 1083810339, 1441520913, 1083810343, 1, 1, 216302015, 1,
    1,
)
B = (
    829859218, 47, 31, 262600311, 6, 452696431, 1, 1092459529,
    1, 1, 1, 18, 286502155, 1, 452696436, 1,
    18, 1, 6, 1, 525200630, 452696436, 1, 595947514,
    6, 188581415, 1, 1, 1, 1, 6, 18,
    12, 25, 1, 12, 6, 25, 6, 18,
    1, 12, 6, 12, 1, 1, 6, 1,
    18, 1, 1, 1, 1,
)


def check():
    six()
    assert read("A") == read("C")
    for label, floors, ppm in (("A", A, 5664390), ("B", B, 3160161)):
        counts, edges, pairs = read(label)
        b = label == "B"
        assert (len(counts), len(edges)) == ((53, 111) if b else (49, 134))
        assert pairs == ({} if b else {0: 1, 65: 1, 127: 2})
        lo, hi = Q(ppm - 1, 10**6), Q(ppm, 10**6)
        lower(counts, edges, b, lo)
        scale = dict(zip(sorted(counts), floors, strict=True))
        witness = dates(counts, edges, scale, hi, 1)
        assert lo < verify(witness, edges, counts) <= hi
        if not b:
            for mask in range(1, 8):
                selected = {u: i for k, (u, i) in enumerate(pairs.items()) if mask & (1 << k)}
                lower(*tie(counts, edges, selected), False, Q(5169048, 10**6))
        print(label, len(counts), "books. Bounds in millionths", ppm - 1, ppm)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
