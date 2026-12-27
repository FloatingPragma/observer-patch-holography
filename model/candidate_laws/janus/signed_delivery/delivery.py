"""A local signed transport experiment following a settled Janus v1 book."""

from bisect import insort
from dataclasses import dataclass
from random import Random

from .. import law, network


@dataclass(frozen=True, eq=False)
class Entry:
    address: int
    position: int
    fresh: tuple
    parents: tuple


def contacts(seals, graph, *, straight=False):
    """At each home use only the two local copies of each seam verdict."""
    result = []
    for h, row in enumerate(graph):
        own, incoming = seals[h]
        swap = [int(not straight and a.w != b[-1].w)
                for a, b in zip(own, incoming, strict=True)]
        for side in range(2):
            result.append(tuple(2*j + (side ^ turn)
                                for j, turn in zip(row, swap, strict=True)))
    assert all(i in result[j] for i, row in enumerate(result) for j in row)
    return result


def release(level, seals, graph, draws):
    """The answering probe reads neither journal of the addressed neighbour."""
    pages = []
    for h, (own, _) in enumerate(seals):
        p = network.pole(own[-1].q, own[-1].w)
        for side in range(2):
            q, u = draws[h][1][side]
            pages.append(law.service(level, h, graph[h][side], p, q, u))
    return pages


def seal(pages, contacts):
    """Keep each atomic exchange at BOTH ends, including the returned verdict."""
    slots = [[(i, page)] for i, page in enumerate(pages)]
    for i, page in enumerate(pages):
        slots[contacts[i][i % 2]].append((i, page))
    return list(map(tuple, slots))


def deliver(level, neighbours, releases, order):
    """Append one entry at a time. Parent references share immutable envelopes."""
    if order not in (0, 1, 2):
        raise ValueError(order)
    n = len(neighbours)
    if len(releases) != n:
        raise ValueError("Missing origin")
    books = [[] for _ in range(n)]
    seen = [{} for _ in range(n)]
    finished = set()
    ready = list(range(n))
    choose = Random(509)

    def enabled(i):
        return i not in finished and all(j in finished or len(books[j]) >= len(books[i])
                                         for j in neighbours[i])

    while ready:
        a = ready.pop(0 if order == 0 else -1 if order == 1 else choose.randrange(len(ready)))
        r = len(books[a])
        parents = []
        fresh = {}
        if r == 0:
            fresh[a] = releases[a]
        else:
            parents.append(books[a][-1])
            for b in neighbours[a]:
                if len(books[b]) < r:
                    assert b in finished
                    continue
                message = books[b][r-1]
                parents.append(message)
                # Send each new page once per outgoing contact. Repeated copies
                # are checked, including arrivals from the same publication.
                for origin, packet in message.fresh:
                    copy = tuple((author, law.relay(level, b//2, a//2, page))
                                 for author, page in packet)
                    if origin in seen[a]:
                        assert seen[a][origin] == copy
                    elif fresh.setdefault(origin, copy) != copy:
                        raise ValueError("Conflicting copies")
        if fresh:
            assert r == 0 or len(parents) == 4
            books[a].append(Entry(a, r, tuple(sorted(fresh.items())), tuple(parents)))
            seen[a].update(fresh)
        else:
            finished.add(a)
        for i in (a, *neighbours[a]):
            if i not in ready and enabled(i):
                insort(ready, i)
    assert len(finished) == n
    return tuple(tuple(book) for book in books)
