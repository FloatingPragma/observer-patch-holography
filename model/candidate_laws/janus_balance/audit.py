"""Read the same ticket stream by exact interval comparisons and direct signs."""

from functools import cache
from random import Random

import networkx as nx

from ..janus import network
from ..janus_exchange.audit import check
from . import law, menu
from .exact import Q


@cache
def shells(level):
    near = network.levels()[level][0].across.tolist()
    dist = dict(
        nx.all_pairs_shortest_path_length(nx.from_dict_of_lists(dict(enumerate(near))))
    )
    ends = {max(d.values()) for d in dist.values()}
    check(len(ends) == 1)
    return near, dist, ends.pop()


@cache
def intervals(weights):
    result = []
    z = Q()
    for w in weights:
        z += w
        result.append(z.coefficients())
    check(z == 1)
    return result


def compare(x, scale, cut):
    """Sign of x/scale minus the cut, by squaring only like signs."""
    a, b, d = cut
    y = x * d - a * scale
    if b == 0:
        return (y > 0) - (y < 0)
    if b < 0:
        return -compare(-x, scale, (-a, -b, d))
    return 1 if y > 0 and y * y > 5 * b * b * scale * scale else -1


def sample(weights, rng):
    left = 0
    size = 1
    while True:
        left = (left << 64) + rng.getrandbits(64)
        size <<= 64
        for i, cut in enumerate(intervals(weights)):
            if compare(left, size, cut) < 0:
                if compare(left + 1, size, cut) <= 0:
                    return i
                break


def independent(
    level,
    seed,
    start,
    books,
    question=law.uniform_after_launch,
    *,
    registered=None,
    protocol=None,
):
    near, dist, end = shells(level)
    n = len(near)
    check(len(books) == n)
    for h, book in enumerate(books):
        p = start[h]
        check(len(book) == end + 2)
        for r, entry in enumerate(book):
            check(entry.tick == r)
            inbound = tuple((j, books[j][r - 1].reply) for j in near[h]) if r else ()
            check(entry.received == inbound)
            check(
                entry.new
                == tuple((j, books[j][0].reply) for j in range(n) if dist[h][j] == r)
            )
            if r > end:
                check(entry.reply is None)
                continue
            rng = Random(f"Janus balance/{seed}/{h}/{r}")
            j = near[h][rng.randrange(3)]
            request, table = (
                (question(h, r), registered)
                if protocol is None
                else protocol(h, r, book)
            )
            if request is None:
                request = (rng.randrange(12), 1)
            m = law.instrument(request, table)
            k = sample(m.masses, rng)
            orient = 1 if rng.getrandbits(64) % 2 else -1
            slots = (sample(m.plus[k], rng), sample(m.minus[k], rng))
            u = menu.AXES[k]
            positive = p == u or u in network.frames.R[p]
            q, w = m.outlets[slots[0 if positive else 1]].tag
            x = orient if positive else -orient
            check(entry.reply == (j, request, (x, q, x * w, w)))
            p = q if w == 1 else network.opp[q]
    return end
