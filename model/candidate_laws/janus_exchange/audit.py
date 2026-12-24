"""Check each first shell and recompute the decisions without the work order."""

from hashlib import sha256

import networkx as nx

from ..janus import network
from . import law


def check(ok):
    if not ok:
        raise ValueError("Janus Exchange comparison failed")


def digest(books):
    return sha256(repr(books).encode()).hexdigest()


def independent(level, seed, opening, request, books, exchange=True):
    """Direct projection, simultaneous disjoint permutations, no local scheduler."""
    near = network.levels()[level][0].across.tolist()
    graph = nx.from_dict_of_lists(dict(enumerate(near)))
    dist = dict(nx.all_pairs_shortest_path_length(graph))
    radii = {max(x.values()) for x in dist.values()}
    check(len(radii) == 1)
    end = radii.pop()
    check(len(books) == len(near) and all(len(b) == end + 2 for b in books))
    current = list(opening)
    for r in range(end + 2):
        reports = []
        signed = []
        for h, book in enumerate(books):
            entry = book[r]
            check(entry.tick == r)
            inbound = tuple((j, books[j][r - 1].reply) for j in near[h]) if r else ()
            check(entry.received == inbound)
            shell = tuple(
                (j, books[j][0].reply) for j in range(len(near)) if dist[h][j] == r
            )
            check(entry.new == shell)
            if r > end:
                check(entry.reply is None)
                continue
            # Reuse the indexed tape only. The update below has no call
            # to service, retain or relay.
            k, q, u = law.instruction(seed, h, r, request(h, r))
            v = current[h]
            x = 1 if u == v or u in network.frames.R[v] else -1
            y = 1 if u == q or u in network.frames.R[q] else -1
            check(entry.reply == (near[h][k], (x, q, y, x * y)))
            reports.append(entry.reply)
            signed.append(q if x == y else network.opp[q])
        if r < end:
            current = signed.copy()
            for h, (j, page) in enumerate(reports):
                if (
                    exchange
                    and h < j
                    and reports[j].peer == h
                    and network.opp[signed[h]] == signed[j]
                    and page.x != reports[j].page.x
                ):
                    current[h], current[j] = signed[j], signed[h]
    return end
