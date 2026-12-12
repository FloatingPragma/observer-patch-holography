"""Exact work-preserving disjoint matches with one negative and three positives."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import networkx as nx

from ....electric import swap_term
from ..charged_standard.study import Meter


def gradients(t, C):
    # A positive unit goes right to left, a negative charge left to right.
    # Keep the edge number to break permutations of equal absolute writes.
    edges = t.seams

    def half(weights):
        if not weights:
            yield (), (0,) * C.shape[1]
            return
        assert len(weights) <= 2
        for rest, base in half(weights[1:]):
            used = {v for j, f in rest for v in edges[j]}
            for i, (u, v) in enumerate(edges):
                if u in used or v in used:
                    continue
                if rest and weights[0] == weights[1] and i >= rest[0][0]:
                    continue
                for f in (weights[0], -weights[0]):
                    yield ((i, f), *rest), tuple(base + f * C[i])

    for weights in ((4,), (1, 1), (3, 1), (4, 1, 1), (3, 1, 1, 1)):
        index = defaultdict(list)
        for tail, y in half(weights[2:]):
            index[y].append(tail)
        for head, x in half(weights[:2]):
            for tail in index[tuple(-v for v in x)]:
                row = head + tail
                if tail and head[-1][0] >= tail[0][0]:
                    continue
                if len({v for k, _ in row for v in edges[k]}) == 2 * len(row):
                    yield row


def allowed(t, g, row):
    # Propagate integer potential on the spanning tree and check EVERY edge.
    J = {t.seams[k]: f for k, f in row}
    ell = {0: 0}
    for a, b in nx.bfs_edges(g, 0):
        ell[b] = ell[a] - J.get((a, b), 0) + J.get((b, a), 0)
    assert all(ell[a] - ell[b] == J.get((a, b), 0) for a, b in t.seams)
    shift = sum(f * f for k, f in row) // 2
    tips = []
    low = []
    free = set(g)
    for k, f in row:
        a, b = t.seams[k]
        free -= {a, b}
        if f < 0:
            a, b = b, a
        if abs(f) >= 3:
            low.append(a)
        if abs(f) != 3:
            tips.append(b)
        assert swap_term(5 if abs(f) >= 3 else 4, 1 if abs(f) != 3 else 4).flux == abs(
            f
        )
    for h in low or sorted(free):
        target = 3 * ell[h] - shift - sum(ell[i] for i in tips)
        for more in combinations(sorted(free - {h}), 3 - len(tips)):
            if sum(ell[i] for i in more) == target:
                yield (tuple(sorted((*tips, *more))), (h,))


def census(t, C):
    g = nx.Graph(t.seams)
    m = Meter(g)
    bridges = {tuple(sorted(e)) for e in nx.bridges(g)}
    field_visible = 0
    closures = []
    counts = defaultdict(lambda: [0, 0])
    for row in gradients(t, C):
        key = "".join(str(abs(f)) for i, f in row)
        counts[key][0] += 1
        for config in allowed(t, g, row):
            counts[key][1] += 1
            field_visible += int(any(t.seams[k] not in bridges for k, _ in row))
            closures.append((m.work(config), config, row))
    prices = sorted({p for p, *_ in closures})
    assert prices[0] < Fraction(1, 3)
    assert field_visible == 0
    winners = []
    for p, (tips, (h,)), row in sorted(closures):
        if p != prices[0]:
            break
        assert len(row) == 1
        ((k, f),) = row
        winners.append([h, *tips, *t.seams[k], f])
    return dict(
        matches=dict(counts),
        nonbridge=field_visible,
        price=str(prices[0]),
        next_single_inventory=str(prices[1]),
        winners=winners,
    )
