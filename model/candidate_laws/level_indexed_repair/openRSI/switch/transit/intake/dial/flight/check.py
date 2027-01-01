"""Which repeated flights can coexist with the recorded orders and intake delays?"""

import csv
from collections import defaultdict, deque
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, pairwise, permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EDGE = run_path(str(HERE.parent / "edge.py"))
LOOPS = EDGE["TEST"]["R"]["LOOPS"]
RING = (112, 149, 190, 227, 180, 141, 112)
SIDES = {tuple(sorted(p)) for p in pairwise(RING)}
CASES = {"A": (43, 27), "B": (47, 28), "AB": (54, 35), "split": (53, 34)}


def contact(mode, u, v):
    return (u, v) if mode == "arrows" else tuple(sorted((u, v)))


def purchase(panel):
    words, _ = panel
    pred, succ, rc, edges, _ = EDGE["expanded"](panel)
    flights = [(a, b) for b, earlier in pred.items() for a in earlier if a[0] != b[0]]
    # Match each retained payment to the actual issue and receipt. Include a
    # second destination even when its receipt comes before the receiving close.
    retained = set(edges)
    used = set()
    earlier = set()
    witness = defaultdict(set)
    labels = {e: h for (v, h), e in rc.items() if v == 0}
    for p in rc.values():
        u, start = p
        block = []
        for j in range(start + 1, min(start + 4, len(words[u]))):
            inc, v = words[u][j]
            if inc:
                break
            ends = [q for q in succ[u, j] if q[0] == v]
            if not ends:
                continue
            (arrival,) = ends
            last = arrival[1]
            while last + 1 < len(words[v]) and words[v][last + 1][0]:
                last += 1
            close = (v, last)
            if (p, close) in retained:
                assert (p, close) not in used
                used.add((p, close))
                block.append((v, arrival == close))
        for (a, final), (b, _) in combinations(block, 2):
            if final:
                earlier.add((u, a, b))
                if u == 0:
                    witness[a, b].add(labels[p])
    assert used == retained and len(used) == len(edges)
    assert {(0, 3, 7), (0, 7, 3)} <= earlier
    first, second = (152, 178) if len(edges) == 4846 else (168, 150)
    assert first in witness[3, 7] and second in witness[7, 3]
    return pred, edges, flights, earlier


def conflicts(earlier, mode):
    """Each set of arrows or links must lose at least one constant flight."""
    orders = defaultdict(set)
    for u, a, b in earlier:
        orders[u].add((a, b))
    cycles = set()
    for u, arcs in orders.items():
        dest = {a for arc in arcs for a in arc}
        assert len(dest) <= 3
        for k in range(2, len(dest) + 1):
            for path in permutations(dest, k):
                if all(pair in arcs for pair in pairwise(path + path[:1])):
                    cycles.add(frozenset(contact(mode, u, v) for v in path))
    return sorted((c for c in cycles if not any(t < c for t in cycles)), key=sorted)


def minimum(cycles):
    # Each bit denotes a cycle. A contact covers all cycles containing it.
    masks = {}
    for i, c in enumerate(cycles):
        for v in c:
            masks[v] = masks.get(v, 0) | (1 << i)

    @cache
    def solve(remaining):
        if not remaining:
            return 0
        # If one contact covers every outstanding cycle that another covers,
        # it is enough to consider the first.
        covers = set(s & remaining for s in masks.values()) - {0}
        maximal = [a for a in covers if not any(a != b and a & b == a for b in covers)]
        choices = {}
        for s in maximal:
            bits = s
            while bits:
                first = bits & -bits
                choices.setdefault(first, []).append(s)
                bits -= first
        candidates = min(
            choices.values(),
            key=lambda group: (len(group), -sum(a.bit_count() for a in group)),
        )
        return 1 + min(solve(remaining ^ s) for s in candidates)

    return solve((1 << len(cycles)) - 1)


def dates(pred, equations, step):
    """Solve date differences on equality components, then check every event."""
    graph = {e: [] for e in pred}
    for x, y, d in equations:
        graph[x].append((y, d))
        graph[y].append((x, -d))
    root, offset = {}, {}
    for e in graph:
        if e in root:
            continue
        root[e] = e
        offset[e] = 0
        todo = [e]
        for x in todo:
            for y, d in graph[x]:
                if y not in root:
                    root[y] = e
                    offset[y] = offset[x] + d
                    todo.append(y)
                assert root[y] == e and offset[y] == offset[x] + d

    start = dict.fromkeys(root.values(), 0)
    out = {x: {} for x in start}
    for y in pred:
        for x in pred[y]:
            a, b = root[x], root[y]
            low = step + offset[x] - offset[y]
            out[a][b] = max(low, out[a].get(b, low))
    todo = deque(start)
    live = set(start)
    visits = 0
    while todo:
        a = todo.popleft()
        live.remove(a)
        visits += 1
        assert visits < 100000
        for b, d in out[a].items():
            if start[b] < start[a] + d:
                start[b] = start[a] + d
                if b not in live:
                    todo.append(b)
                    live.add(b)
    result = {x: start[root[x]] + offset[x] for x in graph}
    assert all(result[y] - result[x] >= step for y in pred for x in pred[y])
    assert all(result[y] - result[x] == d for x, y, d in equations)
    return result


def read_csv(filename, header):
    with (HERE / filename).open(newline="", encoding="ascii") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        yield from reader


def assignment(group, mode, table):
    observed = defaultdict(set)
    for pred, edges, flights, _ in group:
        equal = [(x, y, 100000) for x, y in edges]
        for x, y in flights:
            p = contact(mode, x[0], y[0])
            n = table.get(p, 0)
            if n >= 0:
                equal.append((x, y, 99900 - 4 * n))
        book = dates(pred, equal, 1)
        for x, y in flights:
            observed[contact(mode, x[0], y[0])].add(book[y] - book[x])
    assert table.keys() <= observed.keys()
    assert len(observed) == (560 if mode == "arrows" else 313)
    return {p for p, t in observed.items() if len(t) > 1}


def budgets(data):
    prices = defaultdict(dict)
    for key, mode, u, v, n in read_csv("lags.csv", "trial mode sender receiver lag"):
        u, v, n = int(u), int(v), int(n)
        assert (u, v) not in prices[key, mode] and n >= -1
        prices[key, mode][u, v] = n
    for key, limits in CASES.items():
        for mode, target in zip(("arrows", "links"), limits, strict=True):
            cycles = set()
            exceptions = []
            varying = set()
            # One list of exceptions. In the split test the prices on the
            # retained contacts can differ between A and B.
            scopes = (
                [("A", "split-A"), ("B", "split-B")] if key == "split" else [(key, key)]
            )
            for trials, name in scopes:
                group = [x for arm in trials for x in data[arm]]
                before = set().union(*(x[3] for x in group))
                cycles.update(conflicts(before, mode))
                table = prices[name, mode]
                exceptions.append({p for p, n in table.items() if n == -1})
                varying.update(assignment(group, mode, table))
            assert all(cut == varying for cut in exceptions)
            assert all(c & varying for c in cycles)
            assert minimum(sorted(cycles, key=sorted)) == len(varying) == target
            print(key, mode, len(cycles), "conflicts, minimum", target)


REFERENCE = {
    112: (20, 21, 1),
    149: (14, 15, 2),
    190: (8, 9, 1),
    227: (5, 6, 1),
    180: (8, 9, 1),
    141: (17, 18, 1),
}


def loop_readings(pred, rc, payments, book, scale, basis, paths, roots):
    """Recover the flight difference from six local reports, then omit each one."""
    unit = {}
    for u, (a, b, n) in REFERENCE.items():
        x, y = rc[u, a], rc[u, b]
        assert roots[x] == roots[y]
        row = EDGE["add"](paths[y], paths[x], -1)
        assert not EDGE["reduce_row"](EDGE["add"](row, EDGE["R"], -n), basis)
        unit[u] = Fraction(book[y] - book[x], n)
        assert unit[u] == scale
    pairs = defaultdict(list)
    for x, y in payments:
        pairs[x[0], y[0]].append((x, y))
    assert set(pairs) == {p for u, v in SIDES for p in ((u, v), (v, u))}
    for seq in pairs.values():
        seq.sort()
        assert len(seq) >= 3 and [y for _, y in seq] == sorted(y for _, y in seq)

    def read(times):
        reports = {}
        for prev, u, nxt in zip(
            RING[-2:-1] + RING[:-2], RING[:-1], RING[1:], strict=True
        ):
            incoming = times[pairs[prev, u][0][1]] - times[pairs[nxt, u][0][1]]
            outgoing = times[pairs[u, prev][0][0]] - times[pairs[u, nxt][0][0]]
            reports[u] = (incoming + outgoing) / (2 * unit[u])
        return reports

    # Half a date unit either way at just the issues on one directed link.
    # Compare using doubled dates to keep the check integral.
    baseline = {e: t * 2 for e, t in book.items()}
    original = read(baseline)
    assert sum(original.values()) == 0
    for u, v in pairwise(RING):
        for direction in (-1, 1):
            changed = baseline.copy()
            for x, y in pairs[u, v]:
                changed[x] += direction
            assert all(changed[y] > changed[x] for y in pred for x in pred[y])
            assert all(changed[x] == baseline[x] for x in rc.values())
            assert all(
                changed[y] == baseline[y]
                for y in pred
                if any(x[0] != y[0] for x in pred[y])
            )
            for link, seq in pairs.items():
                assert {changed[y] - changed[x] for x, y in seq} == {
                    scale // 32 - direction * (link == (u, v))
                }
            current = read(changed)
            assert {p for p in current if current[p] != original[p]} == {u}
            assert sum(current.values()) == Fraction(-direction, 2 * scale)


def ring(panels):
    tables = defaultdict(dict)
    for key, *values in read_csv(
        "ring.csv", "trial divisor middle z s unit sender receiver delay"
    ):
        d, j, x, y, unit, u, v, price = map(int, values)
        table = tables[key, d, j, x, y, unit]
        assert (u, v) not in table and price > 0
        table[u, v] = price
    assert {t[:5] for t in tables} == {
        ("A", 7, 50, 0, 0),
        ("A", 7, 20, 7, 0),
        ("A", 13, 80, 13, 0),
        ("B", 7, 50, 18, 4),
        ("B", 26, 160, 77, 25),
    }
    for (key, d, j, x, y, unit), delays in tables.items():
        for i in (2, 6) if key == "A" else (3, 7):
            pred, _, rc, edges, _ = EDGE["expanded"](panels[i])
            assert delays.keys() <= {(a[0], b[0]) for a, b in edges}
            assert unit % 32 == 0
            relevant = [
                (a, b)
                for b in pred
                for a in pred[b]
                if tuple(sorted((a[0], b[0]))) in SIDES
            ]
            assert len(relevant) == 71

            def cost(u, v):
                return delays.get((u, v), unit)

            eq = [(a, b, cost(a[0], b[0])) for a, b in edges]
            eq.extend((a, b, unit // 32) for a, b in relevant)
            book = dates(pred, eq, 1)
            basis = {}
            paths, roots = EDGE["CLOSE"]["forest"](edges, basis)
            loop_readings(pred, rc, relevant, book, 2 * unit, basis, paths, roots)

            def g(u, a, b):
                return Fraction(book[rc[u, b]] - book[rc[u, a]], 2 * unit)

            assert g(110, 21, 22) == 1 and g(110, 29, 30) == 1 + Fraction(x, d)
            assert g(110, 28, 29) == (39 if key == "A" else 36 + Fraction(y, d))
            m = 7 if d == 7 else 13
            p, q = (170, 650) if m == 7 else (320, 1220)
            assert g(233, 2, 3) == Fraction(p, m)
            assert g(233, 3, 4) == Fraction(j, d)
            assert g(233, 3, 5) == 10 and g(233, 5, 6) == Fraction(q, m)
            if key == "B":
                net = sum(cost(a, b) - cost(b, a) for a, b in pairwise(RING))
                assert Fraction(net, 2 * unit) == g(233, 2, 3) - 24
    print(
        "Equal flight R/64 on all 71 ring payments in both clock examples and the control."
    )


def main():
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert sha256((LOOPS / (name + ".json.gz")).read_bytes()).hexdigest() == digest
    panels = list(EDGE["TEST"]["R"]["H"]["panels"]())
    assert len(panels) == 8
    data = defaultdict(list)
    for i in (2, 3, 6, 7):
        item = purchase(panels[i])
        data["AB"[i % 2]].append(item)
        pred, edges, flights, _ = item
        assert (len(edges), len(flights)) == (
            (4846, 4944) if i % 2 == 0 else (4801, 4898)
        )
        dates(pred, [(a, b, 1) for a, b in edges + flights], 0)
    budgets(data)
    ring(panels)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
