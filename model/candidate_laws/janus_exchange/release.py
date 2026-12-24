"""An autonomous transfer test on complete books, with local-only controls."""

from collections import Counter
from hashlib import sha256
import json

import networkx as nx

from ..janus import network
from . import audit, law
from .audit import check


def change(h, own, other):
    """Predict a new decision from two old pages on a common axis."""
    if other.peer == h and own.page.w != other.page.w and own.page.x != other.page.x:
        return other.page.w
    return own.page.w


def read(books):
    """Use only the new decisions at the authors. Keep the final receipt separate."""
    return [
        tuple(h for h, row in enumerate(replies) if row.page.w < 0)
        for replies in zip(
            *(tuple(z.reply for z in book[:-1]) for book in books), strict=True
        )
    ]


def assess(books, exchange):
    """Predict the next local signs. A second reader at the peer can also
    recover each new result, one tick later, from its own received pages.
    """
    moves = 0
    for h, book in enumerate(books):
        for i in range(len(book) - 2):
            a = book[i].reply
            j = a.peer
            # Open only the two reports of the preceding exchange.
            answer = change(h, a, books[j][i].reply) if exchange else a.page.w
            fresh = book[i + 1].reply
            check(fresh.page.w == answer)
            check(dict(books[j][i + 2].received)[h] == fresh)
            moves += int(a.page.w < 0 < answer)
    return moves


def launch(level, seed, places, axis, *, exchange=True, order=0, tilt=False):
    n = network.levels()[level][0].n_homes
    initial = [network.opp[axis] if h in places else axis for h in range(n)]
    oblique = min(network.frames.R[axis])

    def question(h, r):
        return oblique if tilt and r else axis

    books = law.settle(level, seed, initial, question, exchange=exchange, order=order)
    end = audit.independent(level, seed, initial, question, books, exchange)
    if not tilt:
        check(all(len(x) == len(places) for x in read(books)))
    return books, end


def cohort(level, base, number, source, axis):
    s = network.levels()[level][0]
    graph = nx.from_dict_of_lists(dict(enumerate(s.across.tolist())))
    ranges = nx.single_source_shortest_path_length(graph, source)
    sha = sha256()
    histogram = Counter()
    waits = Counter()
    returns = steps = away = 0
    traces = []
    for seed in range(base, base + number):
        books, end = launch(level, seed, [source], axis, order=seed % 3)
        motion = assess(books, True)
        path = [r[0] for r in read(books)]
        check(path[0] == source)
        check(all(i == j or graph.has_edge(i, j) for i, j in zip(path, path[1:])))
        check(sum(i != j for i, j in zip(path, path[1:])) == motion)
        waits[next((i for i, h in enumerate(path) if h != source), 0)] += 1
        histogram[motion] += 1
        returns += int(path[2] == source)
        away += int(max(map(ranges.get, path)) >= 2)
        steps += motion
        traces.append(path)
        sha.update(bytes.fromhex(audit.digest(books)))
    return dict(
        level=level,
        seed=base,
        count=number,
        home=source,
        axis=axis,
        atlas=network.levels()[level][1].mesh[0]["native_sha256"],
        last=end,
        moves=steps,
        returns=returns,
        beyond_one=away,
        first=sorted([k, v] for k, v in waits.items()),
        hist=sorted([k, v] for k, v in histogram.items()),
        traces=traces,
        digest=sha.hexdigest(),
    )


def controls(level):
    s = network.levels()[level][0]
    j = int(s.across[0, 0])
    sha = sha256()
    changed = tilts = encounters = 0
    for seed in range(14182000, 14182016):
        for places in ((), (0,), (0, j)):
            books, end = launch(level, seed, places, 0)
            moved = assess(books, True)
            for h in range(s.n_homes):
                for i in range(end):
                    a = books[h][i].reply
                    b = books[a.peer][i].reply
                    if a.page.w == b.page.w == -1 and b.peer == h:
                        encounters += int(h < a.peer)
                        check(
                            books[h][i + 1].reply.page.w
                            == books[a.peer][i + 1].reply.page.w
                            == -1
                        )
            sha.update(bytes.fromhex(audit.digest(books)))
            if len(places) != 1:
                continue
            changed += int(moved > 0)
            fixed, _ = launch(level, seed, places, 0, exchange=False, order=1)
            check(not assess(fixed, False) and read(fixed) == [(0,)] * (end + 1))
            tipped, _ = launch(level, seed, places, 0, tilt=True, order=2)
            tilts += int(len(read(tipped)[1]) != 1)
            sha.update(bytes.fromhex(audit.digest(fixed)))
            sha.update(bytes.fromhex(audit.digest(tipped)))
    return dict(
        level=level,
        moved=changed,
        tilted_not_single=tilts,
        adjacent_mutual=encounters,
        digest=sha.hexdigest(),
    )


def survey():
    return dict(
        cohorts=[
            cohort(l, base, n, h, q)
            for l in (0, 1)
            for base, n, h, q in ((14182000, 64, 0, 0), (14182100, 16, 7, 2))
        ],
        controls=[controls(l) for l in (0, 1)],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
