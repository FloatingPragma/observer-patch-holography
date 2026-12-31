"""Exact compatibility and sharp limits for the two-clock return at 135."""

from collections import defaultdict
import csv
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "peer_series_read.py"))
D, K, P, V, Z, X, Y, START, BACK = (S[k] for k in ("D", "K", "P", "V", "Z", "X", "Y", "START", "BACK"))
H = D["H"]


def load(chart):
    pins = dict(S["PINS"], phase=D["PHASE"], memory=V["FIRST"], common=H["COMMON"],
                pulse=H["PULSE"], paired=K["PAIRED"], cross=K["MISSED"],
                bypass=K["BYPASS"], second=K["SECOND"])
    cases = {}
    for name, pin in pins.items():
        for key, row in P["new_cases"](chart, name, pin).items():
            if name == "memory" and row.get("prefix"):
                continue
            if name == "pulse" and key.count("/") != 2:
                continue
            if name in S["PINS"]:
                row = S["mounted"](row, row["grants"])
            cases[name, key] = row
    assert len(cases) == 833
    return cases


def certificate(chart, cases, source):
    slopes = {}
    for name, key, *data in source:
        a, b, i, c, j, slope = map(int, data)
        adj = D["panels"](chart, cases[name, key])
        label, = (k for target, k in adj[a, b, i] if target == (b, c, j))
        assert label not in slopes and slope > 0
        slopes[label] = slope
    assert len(slopes) == 49
    return slopes


def offsets(rank, pairs, edges, slopes):
    # A shift is equal on both ends of a payment. Impose equality for
    # every stated slope and nondecreasing shifts in each local journal.
    arcs = [(a, b, 0) for a, b, _, _ in pairs]
    for a, b, label, _ in edges:
        w = slopes.get(label, 0)
        arcs.extend(((a, b, w), (b, a, -w)))
    shift = dict.fromkeys(rank, 0)
    for _ in range(len(rank)):
        changed = False
        for a, b, w in arcs:
            if shift[b] < shift[a]+w:
                shift[b] = shift[a]+w
                changed = True
        if not changed:
            break
    assert all(shift[b] >= shift[a]+w for a, b, w in arcs)
    return shift


def signatures(chart, row, rank):
    # One bit from the receiver's setup. Was this payer heard then?
    paid = {int(h): bytes.fromhex(w) for h, w in row["paid"].items()}
    keys = {}
    for a, b, i in rank:
        prior = b in chart and 3+chart[b][1].index(a) in paid.get(b, b"")
        keys[a, b, i] = a, b, prior
    return keys


def limits(chart, cases, slopes, times):
    parents = defaultdict(set)
    panels = {}
    for case, row in cases.items():
        edges = K["edges"](chart, row)
        rank = P["ranks"](chart, row["books"], edges)
        sig = signatures(chart, row, rank)
        pairs = []
        for word in K["entries"](chart, row["books"]):
            for (a, issued), (b, following) in zip(word, word[1:]):
                pairs.append((a, b, issued, following))
                assert rank[a] <= rank[b]
                if rank[a] == rank[b]:
                    assert issued == following
                    parents[sig[b]].add(sig[a])
        panels[case] = rank, sig, edges, pairs

    height = defaultdict(int)
    for key in TopologicalSorter(parents).static_order():
        height[key] = max((height[p]+1 for p in parents[key]), default=0)
    assert max(height.values()) == 4

    seen, passages = {}, 0
    for (name, key), (rank, sig, edges, pairs) in panels.items():
        series = name in ("series", "refit")
        low = offsets(rank, pairs, edges, slopes)
        high = {a: -int(series and a == START) for a in rank}
        base = {a: 32*k+height[sig[a]] for a, k in rank.items()}
        for a, b, issued, following in pairs:
            assert base[a]-16*issued < base[b]-16*following
            assert low[a] <= low[b] and high[a] <= high[b]
            # Alternative with different travel times. A receiver orders
            # tied receipts by incoming slot. Issue order uses the local word.
            if rank[a] == rank[b] and not issued:
                assert a[1] == b[1] and chart[a[1]][1].index(a[0]) < chart[b[1]][1].index(b[0])
        for a, b, label, _ in edges:
            values = tuple(q[b]-q[a] for q in (base, low, high))
            assert rank[b] == rank[a]+1
            assert values[0] > 16 and values[1] == slopes.get(label, 0) and values[2] >= 0
            assert seen.setdefault(label, values) == values
            passages += 1
        if series:
            n, m = map(int, key.split("/"))
            assert low[BACK]-low[START] == n+m-18
            assert high[BACK]-high[START] == 1
            assert base[BACK]-base[START] == 64*(n+m+15)
    assert (len(seen), passages) == (1925, 118521)
    for n, terms in times.items():
        assert tuple(sum(seen[k][j]*count for k, count in terms.items()) for j in range(3)) == (
            64*n, n-1, 0)


def check():
    chart, *_ = Z["inputs"]()
    cases = load(chart)
    with (HERE / "peer_lower.csv").open(newline="", encoding="ascii") as f:
        rows = csv.reader(f)
        assert next(rows) == ["archive", "case", "payer", "home", "receipt", "target", "delivery", "slope"]
        slopes = certificate(chart, cases, rows)
    limits(chart, cases, slopes, D["earlier"](chart))
    print("833 releases. Every return ratio above n + m - 18 fits, with uniform travel.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions. No arguments needed.")
    check()
