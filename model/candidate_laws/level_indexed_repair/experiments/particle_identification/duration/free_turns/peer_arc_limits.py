"""Exact joint limits for the two baseline intervals and the work flight."""

from collections import defaultdict
import csv
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RING = run_path(str(HERE / "peer_ring_read.py"))
A = RING["A"]
G, B, S, D, K, P, Z, X, Y, U, V = (A[k] for k in ("G", "B", "S", "D", "K", "P", "Z", "X", "Y", "U", "V"))
MEM = D["V"]
R = MEM["R"]
CORNERS = ((0, 0), (0, 3), (2, 0), (2, 3), (0, 18), (7, 0), (7, 18))


def pool(chart):
    rows = B["load"](chart)
    for name, pin in {**G["PINS"], **A["PINS"]}.items():
        for key, row in P["new_cases"](chart, name, pin).items():
            if name != "window":
                row = dict(row, grants=row["fill"]+row["grants"])
            rows[name, key] = row
    memory = P["new_cases"](chart, "memory", MEM["FIRST"])
    corrected = P["new_cases"](chart, "unturned", MEM["FIX"])
    t1, t3 = MEM["compare"](chart, memory, corrected)
    times = D["earlier"](chart)
    assert t1 == times[1] and t3 == times[3]
    for name, data in (("memory", memory), ("unturned", corrected)):
        for key, row in data.items():
            if row.get("prefix"):
                assert (name, key) not in rows
                rows[name, key] = row
    assert len(rows) == 1238
    for name, pin in RING["PINS"].items():
        for key, row in P["new_cases"](chart, name, pin).items():
            rows[name, key] = RING["mounted"](name, key, row)
    assert len(rows) == 1252 and sum(not orders(*case) for case in rows) == 1231
    return rows, times


def orders(name, key):
    if name == "window":
        return A["OPENINGS"][key.split("/")[1]][2]
    if name in ("memory", "unturned"):
        if key.endswith("/ordered"):
            return [(Y, R)] if key.startswith("short") else [(R, X)]
        if key.endswith("/first"):
            return [(X, R)]
    return []


def certificate(chart, rows, source):
    """Expand one representative of each nonzero column entry to its local history."""
    assert next(source) == ["archive", "case", "payer", "home", "receipt", "target", "delivery",
                            *(f"t{t}v{v}" for t, v in CORNERS), "free"]
    slopes = [{} for _ in range(8)]
    seen = set()
    for name, key, *values in source:
        a, b, i, c, j, *delta = map(int, values)
        assert len(delta) == 8 and min(delta) >= 0 and max(delta) > 0
        edges = K["edges"](chart, rows[name, key])
        label, = (k for x, y, k, _ in edges if x == (a, b, i) and y == (b, c, j))
        assert label not in seen
        seen.add(label)
        for column, value in zip(slopes, delta):
            if value:
                column[label] = value
    assert len(seen) == 288 and len(slopes[-1]) == 5
    return slopes


def dates(chart, rows):
    """Resolve equal ranks by the same local setup signatures throughout."""
    parents = defaultdict(set)
    data = {}
    for case, row in rows.items():
        edges = K["edges"](chart, row)
        after = orders(*case)
        rank = P["ranks"](chart, row["books"], edges, after=after)
        sig = B["signatures"](chart, row, rank)
        local = [(a, b, i, j) for word in K["entries"](chart, row["books"])
                 for (a, i), (b, j) in zip(word, word[1:])]
        for a, b, i, j in local:
            if rank[a] == rank[b]:
                assert i == j
                parents[sig[b]].add(sig[a])
        triggers = [(a, b, False, True) for a, b in after]
        data[case] = rank, sig, edges, local, triggers
    height = defaultdict(int)
    for key in TopologicalSorter(parents).static_order():
        height[key] = max((height[p]+1 for p in parents[key]), default=0)
    assert max(height.values()) == 7
    return data, height


def verify(chart, rows, times, slopes):
    data, height = dates(chart, rows)
    # The crossings share the old first passage at 135. Instead allow
    # more time after 18 hears 35, on the way back from the clock at 52.
    mark, = (label for a, b, label, _ in data["series", "10/17"][2]
             if a == (35, 18, 1) and b == (18, 7, 1))
    seen, passages = {}, 0
    for (name, key), (rank, sig, edges, local, triggers) in data.items():
        base = {a: 32*k+height[sig[a]] for a, k in rank.items()}
        for a, b, i, j in local+triggers:
            assert rank[a] < rank[b] or (rank[a] == rank[b] and i == j and height[sig[a]] < height[sig[b]])
            assert base[a]-16*i < base[b]-16*j
        # The first four directions respect the controller. The first
        # and last three cover the larger rectangle using only local order.
        shifts = [B["offsets"](rank, local+triggers if i < 4 else local, edges, col)
                  for i, col in enumerate(slopes[:-1])]
        # Before adding the crossings, V was unbounded when withholding
        # just the window controller. Check this on the original pool.
        if name not in RING["PINS"]:
            B["offsets"](rank, local if name == "window" else local+triggers, edges, slopes[-1])
        early = B["launches"](name, key)
        shifts.append(B["offsets"](rank, local+triggers, edges, {mark: 1}))
        shifts.append({a: -int(a in early) for a in rank})
        for a, b, _, _ in local+triggers:
            assert all(q[a] <= q[b] for q in shifts[-2:])
        for a, b, label, _ in edges:
            diff = (base[b]-base[a], *(q[b]-q[a] for q in shifts))
            assert rank[b] == rank[a]+1
            assert diff[0] > 16 and min(diff[1:]) >= 0
            assert seen.setdefault(label, diff) == diff
            passages += 1
        if name == "refit":
            n, m = map(int, key.split("/"))
            gain = n+m-5
            for shift, (t, v) in zip(shifts, CORNERS):
                assert shift[S["BACK"]]-shift[S["START"]] == gain+t+v
            assert [q[S["BACK"]]-q[S["START"]] for q in shifts[-2:]] == [1, 0]
        if (name, key) == ("joint", "solo/0"):
            assert [q[G["LAST"]]-q[G["FIRST"]] for q in shifts] == [0]*8+[1]
    assert (len(seen), passages) == (3380, 214809)

    def changes(terms):
        return [sum(seen[k][i]*n for k, n in terms.items()) for i in range(1, 10)]

    for n, terms in times.items():
        assert sum(terms.values()) == 2*n
        assert sum(seen[k][0]*count for k, count in terms.items()) == 64*n
        assert changes(terms) == [n-1+t for t, v in CORNERS]+[0, 0]
        assert all(k not in slopes[-1] for k in terms)
    row = rows["window", "1/both"]
    short = D["path"](D["panels"](chart, row), U, V)
    assert changes(short) == [v for t, v in CORNERS]+[0, 0]
    assert sum(slopes[-1].get(k, 0)*n for k, n in short.items()) == 1


def check():
    chart, *_ = Z["inputs"]()
    rows, times = pool(chart)
    with (HERE / "peer_arc_limits.csv").open(newline="", encoding="ascii") as f:
        slopes = certificate(chart, rows, csv.reader(f))
    verify(chart, rows, times, slopes)
    print("1,252 releases, 214,809 passages. Both short intervals vary independently.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions. No arguments needed.")
    check()
