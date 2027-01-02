"""Four-hop timing evidence and a full-panel test of bearing at observer U."""

from collections import Counter, defaultdict
from itertools import groupby, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CUT = 80
SWITCHES = {1, 12, 54, 71, 84}


def ledger(chart, books, homes, cut=None):
    """Index by the ordinal at one end only. Keep outside payers in each wait."""
    sent, received, waits, issue = {}, {}, {}, {}
    for u in sorted(homes):
        i = 0
        indices = Counter()
        for incoming, batch in groupby(books[u], lambda x: x % 8 >= 3):
            i += incoming
            if cut is not None and i > cut:
                break
            rows = list(batch)
            slots = [x % 8 - 3 * incoming for x in rows]
            assert len(set(slots)) == len(rows) <= 3
            assert all(0 <= k < 3 for k in slots)
            peers = [chart[u][int(incoming)][k] for k in slots]
            if incoming:
                assert slots == sorted(slots)
                waits[u, i] = tuple(sorted(peers))
            elif i and cut:
                assert len(rows) == len(waits[u, i])
            for x, v in zip(rows, peers, strict=True):
                indices[x % 8] += 1
                if incoming:
                    received[v, u, indices[x % 8]] = i, x // 8
                else:
                    ticket = (u, v, indices[x % 8])
                    issue[u, i, v] = ticket
                    sent[ticket] = i, x // 8
        if cut is not None:
            assert i > cut
    return sent, received, waits, issue


def matched(sent, received, initial=False):
    pairs = {}
    for key, (i, b) in sent.items():
        if (i or initial) and key in received:
            j, c = received[key]
            assert b == c and j > 0
            pairs[key] = i, j
    return pairs


def calibration(reader, chart, books, at):
    u, p, s, c, d, a, b = (at[k] for k in (2034, 2045, 1941, 2039, 2032, 1937, 1942))
    panel = {u}
    for _ in range(4):
        panel |= {v for w in panel for v in chart[w][0]}
    assert len(panel) == 31
    sent, heard, n, _ = ledger(chart, books, panel, CUT)
    pairs = matched(sent, heard)
    labels, piv, _ = reader["system"](pairs, n)

    def equal(left, right):
        row = Counter(labels[x] for x in left)
        row.subtract(labels[x] for x in right)
        return not reader["reduce"]({k: v for k, v in row.items() if v}, piv)

    waits = {w: [k for k in labels if k[:2] == ("h", w)] for w in panel}
    core = (u, p, s, c, d, b, at[1939], at[2046])
    for w in core:
        assert len(waits[w]) >= 2
        for h in waits[w]:
            assert equal([h], waits[w][:1])
    assert len(waits[c]) == 7

    def price(x, y):
        return [("f", x, y), ("f", y, x), waits[x][0], waits[y][0]]

    for x, y in [(u, p), (u, c), (s, b), (c, d), (b, at[1939]), (p, at[2046])]:
        assert equal(price(x, y), price(u, s))
    # Include one more station to test the directional flight sum.
    another = at[1583]
    assert another not in panel
    sent, heard, n, _ = ledger(chart, books, panel | {another}, CUT)
    more = matched(sent, heard)
    ext, piv2, _ = reader["system"](more, n)
    cycle = [u, s, b, a, d, c, u]
    row = {ext["f", x, y]: 1 for x, y in pairwise(cycle)}
    row.update({ext["f", y, x]: -1 for x, y in pairwise(cycle)})
    assert not reader["reduce"](row, piv2)
    routes = {(x, i, y): j for (x, y, _), (i, j) in pairs.items()}
    gaps = 0
    for i in range(1, CUT):
        v = s if i % 2 else p
        j = routes.get((u, i, v))
        if not j or routes.get((v, j, u)) != i + 1:
            break
        gaps += 1
    return equal, len(pairs), len(more), gaps


def forecast(equal, chart, books, at):
    """Predict paired arrival before giving the reader any S entries after 80."""
    u, s, c, d, a, b = (at[k] for k in (2034, 1941, 2039, 2032, 1937, 1942))
    sent, heard, n, issue = ledger(chart, books, {d, a, b, c, u})

    def arm(i, path):
        terms = []
        for x, y in pairwise(path):
            assert i > CUT
            terms += [("h", x, n[x, i]), ("f", x, y)]
            key = issue[x, i, y]
            if y == s:
                assert key not in heard
                return key, terms
            i, value = heard[key]
            assert value == sent[key][1]
        raise AssertionError("No terminal issue")

    pairs = []
    for i in (82, 85, 88):
        x, left = arm(i, (d, a, b, s))
        y, right = arm(i, (d, c, u, s))
        assert equal(left, right)
        pairs.append((x, y))
    return pairs


def reveal(pairs, sent, heard):
    results = []
    for x, y in pairs:
        i, p = heard[x]
        j, q = heard[y]
        assert p == sent[x][1] and q == sent[y][1]
        assert i == j > CUT
        # The following issue on the second link must miss the same intake.
        u, s, k = y
        assert heard[u, s, k + 1][0] > i
        results.append(i)
    return results


def witness(sent, received, waits, graph):
    """Date every intake and opening issue, using positive unit wait and flight."""
    sends = {k: v for k, v in sent.items() if k[1] in graph}
    receipts = {k: v for k, v in received.items() if k[0] in graph}
    assert sends.keys() == receipts.keys()
    links = {(u, v) for u, v, _ in sends}
    assert links == {(u, v) for u in graph for v in graph[u][0] if v in graph}
    assert len(links) == 450
    adj = defaultdict(list)
    for (u, v, k), (i, b) in sends.items():
        j, c = receipts[u, v, k]
        assert b == c
        adj[u, i].append(((v, j), 1))
        adj[v, j].append(((u, i), -1))

    # One date step represents two units, one for handling and one for flight.
    comp, date = {}, {}
    nc = 0
    for root in list(waits) + [(u, 0) for u in graph]:
        if root in comp:
            continue
        nc += 1
        comp[root] = nc
        date[root] = 0
        todo = [root]
        for x in todo:
            for y, inc in adj[x]:
                if y not in comp:
                    comp[y] = nc
                    date[y] = date[x] + inc
                    todo.append(y)
                assert comp[y] == nc and date[y] == date[x] + inc

    # Reserve at least one full pair between intakes at each station.
    gaps = {}
    for u, i in waits:
        x, y = (u, i - 1), (u, i)
        if x in comp:
            edge = comp[x], comp[y]
            gap = date[x] - date[y] + 1
            gaps[edge] = max(gap, gaps.get(edge, gap))
    origin = Counter()
    for _ in range(nc + 1):
        changed = False
        for (a, b), gap in gaps.items():
            if origin[b] < origin[a] + gap:
                origin[b] = origin[a] + gap
                changed = True
        if not changed:
            return len(sends)
    raise AssertionError("Inconsistent order")


def shapes(graph, at, low):
    """Two original 15-home fits and a continuous family on all 166 books."""
    u, p, s, c = (at[k] for k in (2034, 2045, 1941, 2039))
    assert graph[u][0] == (p, c, s)
    xyz, turn = {u: (0, 0, 0)}, {u: 0}
    todo = [u]
    for x in todo:
        sign = 1 - 2 * sum(xyz[x])
        assert sign in (-1, 1)
        for slot, y in enumerate(graph[x][0]):
            if y not in graph:
                continue
            axis = (turn[x] + slot) % 3
            rot = (axis - graph[y][0].index(x)) % 3
            point = tuple(q + sign * (k == axis) for k, q in enumerate(xyz[x]))
            if y not in xyz:
                xyz[y], turn[y] = point, rot
                todo.append(y)
            assert xyz[y] == point and turn[y] == rot
    assert len(set(xyz.values())) == len(graph) == 166
    # Coordinates in units (1/2, sqrt(3)/2), and the moving side of the cut.
    flat = {w: (2 + 2 * a - b - d, d - b, int(a > 0)) for w, (a, b, d) in xyz.items()}
    original = [
        (2, 0),
        (1, 1),
        (-1, 1),
        (-2, 0),
        (-1, -1),
        (1, -1),
        (-2, 2),
        (-4, 2),
        (-5, 1),
        (-4, 0),
        (4, 0),
        (-1, 3),
        (-5, -1),
        (-4, -2),
        (-2, -2),
    ]
    assert [flat[at[w]] for w in low] == [
        (x, y, int(at[w] == p)) for w, (x, y) in zip(low, original, strict=True)
    ]

    # For each unordered pair, four times squared distance is a + b cos(theta).
    crossed = 0
    for w in flat:
        for v in flat:
            if w >= v:
                continue
            x, y, z = (q - r for q, r in zip(flat[w], flat[v], strict=True))
            before = x * x + 3 * y * y
            x -= 2 * z
            a = x * x + 3 * y * y + 4 * z * z
            b = 2 * z * (3 * y - x)
            assert before >= 4 and a - b >= 4 and 2 * a + b >= 8 and a + b >= 0
            if v in graph[w][0]:
                assert before == a == 4 and b == 0
                crossed += abs(z)
            else:
                assert before > 4 and a > 4
            if {w, v} == {p, s}:
                assert before == 12 and (a, b) == (8, -8)
    return sum(z for _, _, z in flat.values()), crossed


def check(folder=HERE.parent):
    reader = run_path(str(folder / "doors.py"))
    lab = reader["M"]["LAB"]
    data = lab["load"]()
    assert set(reader["M"]["SWITCHES"]) == SWITCHES
    aggregate = Counter()
    for name, length, target in (
        ("202/0", 58, [95, 99, 103]),
        ("202/1", 60, [99, 104, 109]),
        ("5/0", 26, []),
    ):
        level = int(name.split("/")[0])
        chart, at = lab["layout"](level, 0)
        assert shapes(chart, at, reader["LOW"]) == (75, 9)
        totals = Counter()
        trials = [lab["trials"](data[f"{name}/{i}"]) for i in (0, 1)]
        for j, (books, reverse) in enumerate(zip(*trials, strict=True)):
            if j not in SWITCHES:
                continue
            equal, base, plus, gaps = calibration(reader, chart, books, at)
            assert gaps == length
            pairs = forecast(equal, chart, books, at) if level == 202 else []
            # Uncover all final receipts and compare the second priority.
            assert set(books) == set(reverse) == set(chart)
            assert all(lab["reverse_intakes"](books[u]) == reverse[u] for u in chart)
            sent, heard, waits, _ = ledger(chart, books, chart)
            assert reveal(pairs, sent, heard) == target
            total = witness(sent, heard, waits, chart)
            totals.update(base=base, plus=plus, all=total, ties=len(pairs))
        assert totals["base"] == {"202/0": 14093, "202/1": 14099, "5/0": 12620}[name]
        aggregate.update(totals)
        print(name, length, dict(totals))
    assert aggregate == dict(base=40812, plus=43072, all=708370, ties=30)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to keep all checks active")
    check()
