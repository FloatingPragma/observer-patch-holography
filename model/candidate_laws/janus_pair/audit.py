"""Read the same indexed choices by direct projection and a simultaneous swap."""

from functools import cache

import networkx as nx

from ..janus import network
from ..janus_exchange.audit import check
from . import law


@cache
def shells(level):
    near = network.levels()[level][0].across.tolist()
    graph = nx.from_dict_of_lists(dict(enumerate(near)))
    dist = dict(nx.all_pairs_shortest_path_length(graph))
    radii = {max(ds.values()) for ds in dist.values()}
    check(len(radii) == 1)
    return near, dist, radii.pop()


def projection(p, q, u):
    x = 1 if p == u or u in network.frames.R[p] else -1
    y = 1 if q == u or u in network.frames.R[q] else -1
    return x, q, y, x * y


def independent(
    level, seed, start, books, question=law.uniform, *, enabled=True, split=0
):
    near, distance, end = shells(level)
    n = len(near)
    check(len(books) == n and all(len(b) == end + 2 for b in books))
    current = list(start)
    for r in range(end + 2):
        pages = []
        for h, book in enumerate(books):
            entry = book[r]
            check(entry.tick == r)
            inbound = tuple((j, books[j][r - 1].reply) for j in near[h]) if r else ()
            check(entry.received == inbound)
            check(
                entry.new
                == tuple(
                    (j, books[j][0].reply) for j in range(n) if distance[h][j] == r
                )
            )
            if r > end:
                check(entry.reply is None)
                continue
            k, q, u, v = law.instruction(seed, h, r, question(h, r), split)
            a, b = current[h]
            expected = (near[h][k], projection(a, q, u), projection(b, q, v))
            check(entry.reply == expected)
            pages.append(expected)
        if r >= end:
            continue
        left = [a[0] for _, a, b in pages]
        for h, (j, _, b) in enumerate(pages):
            if enabled and h < j and pages[j][0] == h and b[0] == pages[j][2][0]:
                left[h], left[j] = left[j], left[h]
        for h, (_, a, b) in enumerate(pages):
            q = a[1]
            current[h] = (
                q if left[h] == a[2] else network.opp[q],
                q if b[0] == b[2] else network.opp[q],
            )
    return end
