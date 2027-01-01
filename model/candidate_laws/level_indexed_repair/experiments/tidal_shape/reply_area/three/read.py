"""Compare a held work survey to individual receipts on one free release."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
import json
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "local.py"))
PARENTS = (0, 0, 0, 2, 2, 3, 6, 3, 8, 9, 9, 7, 12, 13, 14)
CENTRES = {0: (1, 2, 3), 3: (6, 8, 0)}
LOCAL = {0: (865, (161, 207, 216)), 3: (6055, (1269, 1316, 1512))}
PAIRS = ((0, 1), (0, 2), (1, 2))
EXPECTED = {0: (3754, 3838, 4194), 3: (3742, 3987, 4039)}
SKIP, N = 512, 12110


def contacts(row, inlet=7):
    ids = row["sites"]
    n = len(ids)
    if "depth" in row:
        assert (
            row["kind"] == "long" and 1 <= row["depth"] <= 4 and n == 12 + row["depth"]
        )
    else:
        assert n == dict(work=12, short=15, long=16)[row["kind"]]
    assert len(set(ids)) == n and row["sink"] not in ids
    parents = PARENTS[:11] + (inlet,) + PARENTS[12:]
    edges = {(i, u) for i, u in enumerate(parents[: n - 1], 1)}
    doors = [[(ids + [row["sink"]]).index(u) for u in ds] for ds in row["doors"]]
    slots = [
        {ids.index(u): 3 + j for j, u in enumerate(ds) if u >= 0}
        for ds in row["incoming"]
    ]
    for i, d in enumerate(doors):
        peers = sorted(j for e in edges if i in e for j in e if i != j)
        assert sorted(j for j in d if j != n) == peers == sorted(slots[i])
        assert row["addresses"][i][1] == ids[i] % 2
        assert all((ids[i] - ids[j]) % 2 for j in peers)
    return doors, slots


def settle(row, chart, stock, hands, lane, tapes, inlet=7, x_entries=None):
    """Compare every local word. Check for overlap before each entry."""
    ids = row["sites"]
    n = len(ids)
    doors, slots = chart
    stock = stock.copy() + [0]
    hands = hands.copy()
    logs = [bytearray() for _ in ids]
    lanes = [[i for i, u in enumerate(ids) if u % 2 == b] for b in (0, 1)]
    arrivals = overlap = 0
    todo = sum(stock)
    while stock[-1] < todo:
        paid = defaultdict(list)
        old = sum(stock[:12]) if n > 12 else 0
        if x_entries is not None:
            downstream = old - stock[1]
        for i in lanes[lane]:
            if not stock[i]:
                continue
            for _ in range(min(3, stock[i])):
                k = hands[i]
                logs[i].append(k)
                hands[i] = (k + 1) % 3
                stock[i] -= 1
                j = doors[i][k]
                stock[j] += 1
                if j != n:
                    paid[j].append(slots[j][i])
                if x_entries is not None and i == 1 and j == 0:
                    x_entries.append(downstream)
                if i == 12 and j == inlet:
                    arrivals += 1
                    if "phase" in row and arrivals > SKIP:
                        assert not old
                    overlap += old > 0
        for j, order in paid.items():
            logs[j].extend(sorted(order))
        lane = 1 - lane
    assert logs == tapes
    return hands, lane, arrivals, overlap


def det(g):
    (a, b, c), (d, e, f), (h, i, j) = g
    return a * (e * j - f * i) - b * (d * j - f * h) + c * (d * i - e * h)


def features(g):
    assert all(sum(row) == 1 for row in g)
    assert all(g[i][j] == g[j][i] for i, j in PAIRS)
    singles = tuple(g[i][i] * N for i in range(3))
    pairs = tuple((g[i][i] * g[j][j] - g[i][j] ** 2) * N for i, j in PAIRS)
    return singles, pairs, det(g) * N


def local(tape, slots, b):
    """Only the one observer's book, neighbour names and intake order."""
    counts = Counter(tape)
    turns = counts[0]
    assert turns == counts[1] == counts[2]
    replies = tuple(counts[slots[b][v]] for v in CENTRES[b])
    m, expected = LOCAL[b]
    assert replies == expected and 3 * turns - sum(replies) == m
    r = [F(x, turns) for x in replies]
    return gram(r)


def gram(r):
    q = [1 - x for x in r]
    return [
        [(r[i] if i == j else 0) + x * y / sum(q) for j, y in enumerate(q)]
        for i, x in enumerate(q)
    ]


def work(row):
    chart = contacts(row)
    assert row["stock"] == [2] * 12
    first, lane, _, _ = settle(
        row, chart, [1] * 12, row["first"], 0, [bytes.fromhex(b) for b in row["words"]]
    )

    def purchase(i, m):
        stock = [m * int(i == j) for j in range(12)]
        tapes = [bytes.fromhex(b) for b in row["purchases"][f"{i}-{m}"]]
        end, _, _, _ = settle(row, chart, stock, first, lane, tapes)
        assert (end == first) == (m not in (864, 6054))
        return tapes

    grids = {}
    for b, (m, _) in LOCAL.items():
        g = local(purchase(b, m)[b], chart[1], b)
        purchase(b, m - 1)
        _, p, v = features(g)
        assert p == EXPECTED[b] and v == 1974
        grids[b] = g
    cols = {}
    for j in (0, 1, 2, 3, 6, 8):
        logs = purchase(j, N)
        assert all(t.count(0) == t.count(1) == t.count(2) for t in logs)
        cols[j] = [F(t.count(0), N) for t in logs]
    for b, neighbours in CENTRES.items():
        held = [
            [cols[j][i] - cols[b][i] - cols[j][b] + cols[b][b] for j in neighbours]
            for i in neighbours
        ]
        assert held == grids[b]
    return grids, {(i, j): cols[j][i] for i in cols for j in cols}


def measure(tour, doors, b):
    neighbours = CENTRES[b]
    incidence = Counter()
    menu = defaultdict(Counter)
    for s in tour:
        marks = tuple(doors[b][s[b]] == j or doors[j][s[j]] == b for j in neighbours)
        incidence[marks] += 1
        menu[tuple(s[j] for j in neighbours)][doors[b][s[b]]] += 1
    assert len(menu) == 26
    sizes = Counter()
    for last, counts in menu.items():
        allowed = {j for j, k in zip(neighbours, last, strict=True) if doors[j][k] != b}
        assert set(counts) == allowed and len(set(counts.values())) == 1
        sizes[len(allowed)] += counts.total()
    singles = tuple(sum(n for t, n in incidence.items() if t[i]) for i in range(3))
    pairs = tuple(
        sum(n for t, n in incidence.items() if t[i] and t[j]) for i, j in PAIRS
    )
    triple = incidence[True, True, True]
    assert sizes[1] == triple and sizes[2] == sum(pairs) - 3 * triple
    assert sizes.total() == N
    return (singles, pairs, triple), sum(n * log(k) for k, n in sizes.items()) / N


def cleared_prefix(logs, chart, inlet, extra):
    """Recover the first cut even if the opening grant overlaps early trips."""
    doors, slots = chart
    remaining = [0] * 12
    remaining[7] = extra
    remaining[inlet] += SKIP
    # Count the prefix of issues spent at clearance. The next entrance
    # has not arrived. Every departure consumes one grant or one receipt.
    sends = [iter(v for v in tape if v < 3) for tape in logs[:12]]
    incomes = [Counter() for _ in range(12)]
    incomes[inlet][slots[inlet][12]] = SKIP
    issued = [[] for _ in range(12)]
    while any(remaining):
        i = next(u for u, n in enumerate(remaining) if n)
        k = next(sends[i])
        issued[i].append(k)
        remaining[i] -= 1
        j = doors[i][k]
        if j < 12:
            remaining[j] += 1
            incomes[j][slots[j][i]] += 1
    it, last = [], []
    for tape, out, inc in zip(logs[:12], issued, incomes, strict=True):
        k = len(out) + inc.total()
        assert [v for v in tape[:k] if v < 3] == out
        assert Counter(v for v in tape[:k] if v >= 3) == inc
        last.append(out[-1])
        it.append(iter(tape[k:]))
    return it, last


def paths(row, inlet, length):
    chart = contacts(row, inlet)
    doors, slots = chart
    logs = [bytes.fromhex(b) for b in row["words"]]
    m = 900000 if row["kind"] == "long" else 60000
    budget = [0] * (len(doors) - 1) + [m]
    if "phase" in row:
        budget[-1], budget[7] = 100000, row["phase"]
    assert row["stock"] == [x + 1 for x in budget]
    _, _, entries, bad = settle(row, chart, budget, row["first"], 0, logs, inlet)
    assert entries == logs[inlet].count(slots[inlet][12])
    print(
        row["level"],
        row["priority"],
        row["kind"],
        "entrances",
        entries,
        "overlaps",
        bad,
        flush=True,
    )
    if row["kind"] == "short":
        return entries, bad, doors, [], []
    assert (not bad or "phase" in row) and entries > SKIP + length
    # This decoder receives no service numbers, no grant times and no
    # previous last-door state. Read all twelve journals sequentially.
    it = [iter(tape) for tape in logs[:12]]
    last = [None] * 12
    tour = []
    visits = []
    start = 0
    if "phase" in row:
        it, last = cleared_prefix(logs, chart, inlet, row["phase"])
        start = SKIP
    for j in range(start, entries):
        if SKIP <= j < SKIP + length:
            assert None not in last
            tour.append(tuple(last))
        elif j == SKIP + length:
            assert tuple(last) == tour[0] and len(set(tour)) == length
        visited = set()
        sent = heard = 0
        i, v = 12, inlet
        while v < 12:
            visited.add(v)
            receipt = next(it[v])
            assert receipt == slots[v][i]
            if v == 0 and receipt == slots[0][3]:
                heard += 1
            last[v] = next(it[v])
            assert last[v] < 3
            i, v = v, doors[v][last[v]]
            if i == 3 and v == 0:
                sent += 1
        if SKIP <= j < SKIP + length:
            visits.append((visited, sent, heard))
    assert all(next(x, None) is None for x in it)
    return entries, bad, doors, tour, visits


def survey(row, grids):
    entries, bad, doors, tour, visits = paths(row, 7, N)
    if row["kind"] == "short":
        return entries, bad
    CLOCK["shifted"](doors, tour, visits)
    ent = {}
    for b in CENTRES:
        observed, ent[b] = measure(tour, doors, b)
        assert observed == features(grids[b])
    assert abs(ent[3] - ent[0] - 18 * log(1.5) / N) < 1e-14
    print("Conditional entropies", ent, flush=True)
    return entries, bad


def check():
    rows = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    assert len(rows) == 12
    index = {(r["level"], r["priority"], r["kind"]): r for r in rows}
    for n in (2, 202):
        for priority in (False, True):
            w, short, full = (index[n, priority, k] for k in ("work", "short", "long"))
            for row in w, short:
                assert row["sites"] == full["sites"][: len(row["sites"])]
                assert row["first"] == full["first"][: len(row["sites"])]
            slots = contacts(full)[1]
            x, y = (
                CLOCK["observe"](bytes.fromhex(full["words"][b]), slots[b], CENTRES[b])
                for b in CENTRES
            )
            a, b, n_hat, held = CLOCK["infer"](x, y, gram)
            print("Local counts", x, y, n_hat, held)
            assert x == (21, (7, 9, 47), 424)
            assert y == (846, (1831, 329, 378), 980)
            assert held == 1404
            assert n_hat == N
            expected = CLOCK["joint"](x, y)
            grids, paid = work(w)
            assert expected == paid
            assert paid[2, 6] * N == 486
            CLOCK["five"](paid)
            assert (a, b) == (grids[0], grids[3])
            assert survey(short, grids) == (3346, 0 if n == 2 else 2)
            assert survey(full, grids) == (19173 if n == 2 else 19172, 0)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
