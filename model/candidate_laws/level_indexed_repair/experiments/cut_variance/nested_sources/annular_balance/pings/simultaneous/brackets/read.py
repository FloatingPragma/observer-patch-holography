"""Causal brackets on fixed bilateral tickets and the witnesses’ own receipt clocks."""

from pathlib import Path
from runpy import run_path
from collections import defaultdict, deque
from argparse import ArgumentParser
import json
import gzip


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def graph(words, sites, orig, sink, dec):
    issue, receive, _, local = dec(words, sites, orig, sink)
    succ = defaultdict(set)
    pred = defaultdict(set)
    records = {}

    def edge(a, b):
        succ[a].add(b)
        pred[b].add(a)

    for h, ev in local.items():
        previous = None
        for ticket, sent, credit, page, payload in ev:
            node = (h, ticket, sent)
            records[node] = (credit, page, payload)
            if previous is not None:
                edge(previous, node)
            previous = node
    for t, (h, c, e, b) in receive.items():
        edge((t[0], t, True), (h, t, False))
    return succ, pred, records


def reach(edges, node):
    seen = {node}
    q = deque([node])
    while q:
        for y in edges[q.popleft()]:
            if y not in seen:
                seen.add(y)
                q.append(y)
    seen.remove(node)
    return seen


def build(p):
    cut = p.parents[2]
    data = load(cut / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in data["sites"].items()}
    sg = load(p / "books.json.gz")
    db = load(p / "simultaneous/simultaneous.json.gz")
    rd = run_path(str(p / "simultaneous/read.py"))
    orig = run_path(str(p / "read.py"))["origins"]
    arms = {}
    for m in ("2", "3"):
        old = data["modes"]["location"]["runs"][m]["words"]
        for added, fresh in [
            ("alone", sg["arms"][m]["57"]),
            ("joint", db[m + "/36,57"]),
        ]:
            for historical in (False, True):
                o = orig(sites, {} if historical else old)
                w = (
                    {
                        s: old.get(s, "") + fresh.get(s, "")
                        for s in old.keys() | fresh.keys()
                    }
                    if historical
                    else fresh
                )
                arms[m, added, historical] = graph(
                    w, sites, o, data["sink"], rd["decode"]
                )
    return arms


def chain(edges, start, end):
    queue = deque([start])
    prev = {start: None}
    while queue:
        x = queue.popleft()
        if x == end:
            path = []
            while x is not None:
                path.append(x)
                x = prev[x]
            return list(reversed(path))
        for y in sorted(edges[x]):
            if y not in prev:
                prev[y] = x
                queue.append(y)
    raise ValueError("The strict path is absent")


def markers(graphs, start, end, columns):
    earlier = set.intersection(*(reach(b, start) for _, b, _ in graphs))
    later = set.intersection(*(reach(f, end) for f, _, _ in graphs))
    by_edge = [defaultdict(list), defaultdict(list)]
    for hits, by in zip((earlier, later), by_edge, strict=True):
        for e in hits:
            home, ticket, sent = e
            if sent or home in (34, 57):
                continue
            if (
                len({tuple(stamp[e][i] for i in columns) for _, _, stamp in graphs})
                == 1
            ):
                by[home, ticket[0]].append(e)
    before, after = by_edge
    homes = {h for h, _ in before} & {h for h, _ in after}
    stamp = graphs[0][2]
    pairs = []
    for h, j in before:
        if h >= j or (j, h) not in before or (h, j) not in after or (j, h) not in after:
            continue
        chosen = []
        for edge in ((h, j), (j, h)):
            low = max(before[edge], key=lambda x: stamp[x][0])
            high = min(after[edge], key=lambda x: stamp[x][0])
            chosen.append((low, high))
        gaps = [stamp[b][0] - stamp[a][0] for a, b in chosen]
        pairs.append((max(gaps), sum(gaps), h, j, chosen))
    return homes, sorted(pairs)


def affine_rates(graphs):
    # Normalize 138's receipt dates to j and write 57's dates as d+qn.
    # Each pair of cross-clock causal inequalities constrains the same offset.
    from fractions import Fraction as Q

    low, high = set(), set()
    for forward, backward, stamps in graphs:
        dates = {
            h: {stamps[n][0]: n for n in stamps if n[0] == h and not n[2]}
            for h in (57, 138)
        }
        before, after = (
            reach(forward, dates[138][1529]),
            reach(backward, dates[138][1530]),
        )
        assert [n for n, s in sorted(dates[57].items()) if s in before & after] == list(
            range(1909, 1918)
        )
        for n, event in dates[57].items():
            past, future = reach(backward, event), reach(forward, event)
            low.update((n, j) for j, v in dates[138].items() if v in past)
            high.update((n, j) for j, v in dates[138].items() if v in future)
            if n + 1 in dates[57]:
                between = future & reach(backward, dates[57][n + 1])
                assert sum(v in between for v in dates[138].values()) < 2
    lower, upper = Q(0), None
    for n, j in low:
        for m, k in high:
            if n == m:
                assert j < k
            else:
                boundary = Q(k - j, m - n)
                if m > n:
                    upper = boundary if upper is None else min(boundary, upper)
                else:
                    lower = max(lower, boundary)
    assert (lower, upper) == (0, Q(1, 8))
    ratio = Q(1, 9)
    offset_lo = max(j - ratio * n for n, j in low)
    offset_hi = min(k - ratio * m for m, k in high)
    assert offset_lo < offset_hi
    return dict(
        strictRateRatio=[str(lower), str(upper)],
        exampleRatio=str(ratio),
        possibleCommonOffsetAtExample=[str(offset_lo), str(offset_hi)],
        receiptsAt57Between138Receipts1529And1530=list(range(1909, 1918)),
    )


def read(pings):
    all_arms = build(pings)
    t = (57, 1, 640)
    rt = (34, 1, 641)
    send, got, reply, finish = (
        (57, t, True),
        (34, t, False),
        (34, rt, True),
        (57, rt, False),
    )
    extra = (57, (36, 2, 640), False)
    result = {}
    for hist, name in ((False, "fresh"), (True, "withSourceRecords")):
        gs = [g for key, g in all_arms.items() if key[2] == hist]
        census = {
            "activeOtherHomes": [len({e[0] for e in s} - {34, 57}) for _, _, s in gs]
        }
        for leg, start, end in (
            ("outward", send, got),
            ("return", reply, finish),
            ("whole", send, finish),
        ):
            comparison = {}
            for criterion, cols in (
                ("sameTicket", ()),
                ("sameCredit", (0, 2)),
                ("samePage", (0, 1, 2)),
            ):
                homes, pairs = markers(gs, start, end, cols)
                comparison[criterion] = dict(
                    homes=len(homes), home36=36 in homes, mutualPairs=len(pairs)
                )
            if leg != "whole":
                # Paths may cross stations many times; direct tickets nevertheless
                # have no strictly intermediate recorded event in these four runs.
                assert all(not reach(f, start) & reach(b, end) for f, b, _ in gs)
            if leg == "whole" and hist:
                cost, total, h, j, bounds = pairs[0]
                assert (cost, total, h, j) == (3, 4, 103, 138)
                comparison["optimum"] = dict(
                    maximumGap=cost,
                    sumOfGaps=total,
                    ties=sum(row[:2] == (cost, total) for row in pairs),
                )
                certificates = []
                for lo, hi in bounds:
                    paths = []
                    for f, _, clock in gs:
                        lower_path = chain(f, lo, start)
                        upper_path = chain(f, end, hi)
                        paths.append(
                            [
                                [n[1] for n, y in zip(p, p[1:]) if n[0] != y[0]]
                                for p in (lower_path, upper_path)
                            ]
                        )
                    certificates.append(
                        dict(
                            early=[lo, gs[0][2][lo]],
                            late=[hi, gs[0][2][hi]],
                            crossings=paths,
                        )
                    )
                comparison["mutualCertificates"] = certificates
                lo138, hi138 = bounds[1]
                assert all(
                    gs[i][2][lo138][0] == 1529 and gs[i][2][hi138][0] == 1530
                    for i in range(4)
                )
                for i in (1, 3):
                    f, _, clock = gs[i]
                    assert (clock[extra][0], clock[finish][0]) == (1915, 1916)
                    assert all(
                        b in reach(f, a)
                        for a, b in (
                            (lo138, send),
                            (send, extra),
                            (extra, finish),
                            (finish, hi138),
                        )
                    )
                lower36, upper36 = (36, (21, 0, 644), False), (36, (57, 0, 640), False)
                for f, _, clock in gs:
                    assert send in reach(f, lower36) and upper36 in reach(f, finish)
                comparison["36Anchors"] = [[s[lower36], s[upper36]] for _, _, s in gs]
            census[leg] = comparison
        if hist:
            census["affineRates"] = affine_rates(gs)
        result[name] = census
    assert result["fresh"]["whole"]["sameTicket"]["homes"] == 0
    assert result["withSourceRecords"]["whole"]["samePage"]["mutualPairs"] == 22
    return result


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--pings", type=Path, default=Path(__file__).resolve().parents[2])
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    text = (
        json.dumps(read(a.pings.resolve()), sort_keys=True, separators=(",", ":"))
        + "\n"
    )
    out = Path(__file__).with_name("readings.json")
    if a.record:
        out.write_text(text)
    assert out.read_text() == text
    print(
        "Verified matched mutual-payment brackets in all four source and drive preparations."
    )
