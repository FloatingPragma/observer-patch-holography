"""Causal reach on Rays' 20-home releases. No scheduler ticks enter the order."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from flint import arb, arb_mat, ctx

from model.candidate_laws.rays.geometry.caps import (
    BITS,
    inner,
    normed,
    solve_labels,
    sumvec,
)
from model.candidate_laws.rays.geometry.records import SEEDS, distance, infer, read


def edges(books, graph):
    """Events are (addition, home). Retain every possible immediate sender."""
    links = {}
    for j, pages in sorted(books.items()):
        assert len(pages) == 6
        for k, page in enumerate(pages[1:], 1):
            links[(k, j), (k + 1, j)] = dict(kind="local")
            # After the two corner rounds every holder republishes the
            # complete corner book. Other transitions send just the frontier.
            offers = {
                i: set.union(*books[i][:3]) if k == 3 else books[i][k - 1]
                for i in graph[j]
            }
            assert page <= set.union(*offers.values())
            for i in sorted(graph[j]):
                hits = offers[i] & page
                if not hits:
                    continue
                alone = hits - set.union(*(offers[h] for h in graph[j] if h != i))
                links[(k, i), (k + 1, j)] = dict(
                    kind="unique" if alone else "multiple",
                    witness=min(alone or hits),
                    received=len(hits),
                    unique=len(alone),
                )
    return links


def closure(events, links, unique):
    future = {e: set() for e in events}
    for (x, y), witness in links.items():
        if not unique or witness["kind"] != "multiple":
            assert x[0] + 1 == y[0]
            future[x].add(y)
    for e in reversed(events):
        for child in list(future[e]):
            future[e].update(future[child])
    return {(x, y) for x in events for y in future[x]}


def placement(graph, faces, sides, points, books, entries):
    near = {i: {x for e in sides if i in e for x in e if x != i} for i in points}
    labels = solve_labels(points, near)
    u = {i: normed(sumvec([labels[v] for v in faces[i]])) for i in graph}
    # Deliberately arbitrary latitude control. The angle is a choice of
    # embedding, and is never interpreted as distance measured by a home.
    angle = arb.pi() / 720
    q = {}
    signs = {}
    for i in graph:
        word = entries[min(books[i][0])]
        assert word[0][-1] == word[1][-1] and abs(word[0][-1]) == 53
        s = signs[i] = word[0][-1] // 53
        q[i] = tuple(x * angle.cos() for x in u[i]) + (s * angle.sin(),)
        assert abs(inner(q[i], q[i]) - 1) < arb("1e-40")
    span = next(
        group
        for group in combinations(sorted(graph), 5)
        if abs(arb_mat([list(q[h]) + [1] for h in group]).det()) > arb("1e-6")
    )
    return u, q, signs, span


def verify(events, relation, lab, delta):
    # The metric is a(eta)^2 times (-deta^2 + dOmega^2). A factor
    # a(eta)>0 leaves causal reach unchanged. Dots avoid acos at antipodes.
    times = [0]
    for gap in delta:
        times.append(times[-1] + gap)
    thresholds = {
        t: (arb.pi() * t / 180).cos()
        for t in set(b - a for a in times for b in times if 0 < b - a < 180)
    }
    dots = {(i, j): inner(u, v) for i, u in lab.items() for j, v in lab.items()}
    min_gap = 2
    outcomes = Counter()
    for x in events:
        for y in events:
            if x == y:
                continue
            t = times[y[0] - 1] - times[x[0] - 1]
            p = dots[x[1], y[1]]
            if t == 0:
                assert p < 1
            if 0 < t < 180:
                gap = p - thresholds[t]
                assert gap > 0 or gap < 0
                min_gap = min(min_gap, float(abs(gap).lower()))
                reach = gap > 0
            else:
                assert t != 180
                reach = t > 180
            assert reach == ((x, y) in relation), (x, y)
            outcomes["future" if reach else "other"] += 1
    return dict(
        pairs=sum(outcomes.values()),
        related=outcomes["future"],
        minimum_abs_dot_gap=round(min_gap, 10),
    )


def build(seed):
    books, entries = read(20, seed)
    G, F, E, P = infer(books)
    D = {i: distance(G, i) for i in G}
    events = sorted((k, h) for h in G for k in range(1, 7))
    links = edges(books, G)
    u, q, signs, span = placement(G, F, E, P, books, entries)
    summary = dict(
        seed=seed,
        events=len(events),
        affine_span_witness=span,
        edges=dict(sorted(Counter(t["kind"] for t in links.values()).items())),
    )
    exported = dict(
        seed=seed,
        events=events,
        links=[dict(source=x, target=y, **w) for (x, y), w in sorted(links.items())],
        unit_sphere={h: list(map(float, u[h])) for h in sorted(G)},
        unit_three_sphere={h: list(map(float, q[h])) for h in sorted(G)},
        sign=signs,
    )
    for name, gaps in (("eligible", [43] * 5), ("unique_only", [43, 1, 43, 1, 43])):
        relation = closure(events, links, name == "unique_only")
        hop = [0]
        for g in gaps:
            hop.append(hop[-1] + int(g == 43))
        assert relation == {
            (x, y)
            for x in events
            for y in events
            if x[0] < y[0] and D[x[1]][y[1]] <= hop[y[0] - 1] - hop[x[0] - 1]
        }
        summary[name] = dict(
            gaps_degrees=gaps,
            ordered_pairs=len(relation),
            spacelike_unordered_pairs=len(events) * (len(events) - 1) // 2
            - len(relation),
            sphere=verify(events, relation, u, gaps),
            three_sphere=verify(events, relation, q, gaps),
        )
        exported[name] = dict(gaps_degrees=gaps, pairs=sorted(relation))
    # Independent check of the fixed-bearing flat-space obstruction.
    c = arb(5).sqrt() / 3
    for i in G:
        for j in G[i]:
            assert abs(inner(u[i], u[j]) - c) < arb("1e-45")
        antipodes = [j for j in G if D[i][j] == 5]
        assert len(antipodes) == 1 and abs(inner(u[i], u[antipodes[0]]) + 1) < arb(
            "1e-45"
        )
    assert 2 * (3 * c.acos() / 2).sin() > 1 + c
    return summary, exported


def check(path=None):
    if not __debug__:
        raise RuntimeError("Causal checks require assertions")
    with ctx.workprec(BITS):
        results = [build(s) for s in SEEDS]
    for name in ("eligible", "unique_only"):
        assert results[0][1][name] == results[1][1][name]
    if path is not None:
        with Path(path).open("x") as f:
            json.dump([book for row, book in results], f, separators=(",", ":"))
            f.write("\n")
    return [row for row, book in results]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--export", help="New JSON file for events, edges, closures and coordinates"
    )
    print(json.dumps(check(parser.parse_args().export), indent=2))
