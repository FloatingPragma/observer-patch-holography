"""Prepared contact rule. The only private message is one consumable sign pattern."""

from random import Random

import numpy as np
from flint import arb, ctx

from .instrument import blank, expose, phi, P
from .frames import ports, move

vertices = (
    (-1, 2, 0),
    (1, 2, 0),
    (-1, -2, 0),
    (1, -2, 0),
    (0, -1, 2),
    (0, 1, 2),
    (0, -1, -2),
    (0, 1, -2),
    (2, 0, -1),
    (2, 0, 1),
    (-2, 0, -1),
    (-2, 0, 1),
)
# A signed 2 in the vertex table denotes a signed golden ratio.
keys = ((6, 0), (6, 3), (6, 9))
seed = 23122609


def unit_axes():
    g = (1 + arb(5).sqrt()) / 2
    coeff = {-2: -g, -1: -1, 0: 0, 1: 1, 2: g}
    return tuple(tuple(coeff[v] for v in row) for row in vertices)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def bids(index, address, charts, question, reverse):
    """Interval decisions on progressively revealed bits of two private cube proposals."""
    order = (1, 0) if reverse else (0, 1)
    streams = [Random(f"{seed}/{index}/{address}/{i}") for i in range(2)]
    pieces = [None, None]
    depths = [0, 0]
    while True:
        with ctx.workprec(max(depths) + 112):
            axes = unit_axes()
            votes = {}
            for i in order:
                while True:
                    old = pieces[i] or (0, 0, 0)
                    part = tuple((a << 32) + streams[i].getrandbits(32) for a in old)
                    pieces[i] = part
                    depths[i] += 32
                    L = 1 << depths[i]
                    v = tuple(arb(2 * a + 1 - L, 1) / L for a in part)
                    norm = dot(v, v)
                    if norm > 1:
                        pieces[i] = None
                        depths[i] = 0
                        continue
                    if not (0 < norm < 1):
                        break
                    ds = tuple(dot(v, axes[a]) for a in charts[i])
                    if any(0 in proj for proj in ds):
                        break
                    p = charts[i].index(question)
                    votes[i] = (
                        ds[p] ** 2 / norm,
                        tuple(1 if proj > 0 else -1 for proj in ds),
                    )
                    break
            if len(votes) < 2:
                continue
            a, b = votes[0][0], votes[1][0]
            if a > b or b > a:
                return int(b > a), tuple(votes[j][1] for j in (0, 1))


def rechart(word, f, g):
    return tuple(move(x, f, g) for x in word)


def transport(slots, f, g):
    return tuple(rechart(x, f, g) for x in slots)


def receive(book, k, slots):
    if k in book:
        if book[k] != slots:
            raise ValueError("inconsistent duplicate")
        return False
    book[k] = slots
    return True


def repair(offers, toss):
    left, right = offers
    if left == right == blank:
        return None
    x = left if left == right else offers[toss()]
    return x, x


def read(log, through=None):
    book = {}
    for wave, arrivals in log:
        if through is None or wave <= through:
            for k, slots in arrivals.items():
                if not receive(book, k, slots):
                    raise ValueError("duplicate in incremental record")
    return book


def run(screen, index, questions=(0, 1, 0), mode="live", setting=P, reverse=False, swap=False):
    """One to three prescribed contacts on corner 6, with the same publication rule."""
    if not 1 <= len(questions) <= len(keys) or any(q not in ports for q in questions):
        raise ValueError("Expected one to three questions from the twelve ports")
    path = dict(zip(keys[:len(questions)], questions, strict=True))
    return execute(screen, index, {6: (path, swap)}, setting, reverse, mode=mode, closed=False)


def execute(screen, index, laps, setting=P, reverse=False, *, mode="live", closed=True):
    """Serve paths in contact order, then issue incremental records until quiet."""
    if mode not in ("live", "single", "reuse"):
        raise ValueError(mode)
    _, adj, F, at, sides, addresses = screen

    def order(xs):
        return sorted(xs, reverse=reverse)

    homes = order(adj)
    books = {h: {} for h in homes}
    history = {h: [] for h in homes}
    readings = {}
    used = set()
    for vertex in order(laps):
        questions, swap = laps[vertex]
        memory = None
        owner = None
        for k, q in questions.items():
            a = k[0]
            edge = addresses[k]
            owners = (sides[edge], sides[edge[::-1]])
            assert owners[1] in adj[owners[0]]
            assert owner is None or owner == owners[0]
            frames = tuple(F[h, a] for h in owners)
            if memory is None:
                signs = (1, -1) if swap else (-1, 1)
            else:
                signs = (memory[frames[0].index(q)],) * 2
            pending = {}
            for j in order((0, 1)):
                pending[j] = expose(frames[j], signs[j] * np.eye(12)[q], setting)
            local = (pending[0], pending[1])
            offers = tuple(
                rechart(w, f, ports) for w, f in zip(local, frames, strict=True)
            )
            if setting == phi:
                assert repair(offers, lambda: None) is None
                continue
            j, patterns = bids(index, k, frames, q, reverse)

            if mode == "single":
                j = 0

            def nominate():
                assert k not in used
                used.add(k)
                if mode == "single":
                    return Random(f"{seed}/{index}/single").getrandbits(1)
                return j

            slots = repair(offers, nominate)
            if slots is None:
                raise ValueError("No resolved pulse")
            readings[k] = (owners, local)
            for h in owners:
                receive(books[h], k, transport(slots, ports, F[h, a]))
            polarity = signs[offers.index(slots[0])]
            if memory is None or mode != "reuse":
                row = patterns[j]
                factor = polarity * row[frames[j].index(q)]
                memory = tuple(factor * row[frames[j].index(t)] for t in frames[1])
            else:
                memory = tuple(memory[frames[0].index(t)] for t in frames[1])
            owner = owners[1]

        if closed and setting != phi:
            assert owner == sides[addresses[vertex, 1]]
    if setting == phi:
        assert not used and not readings
        return readings, history

    def add(wave, delta, corner):
        for h in homes:
            if delta[h]:
                history[h].append(
                    (
                        wave,
                        {
                            k: transport(slots, F[h, k[0]], ports) if corner else slots
                            for k, slots in delta[h].items()
                        },
                    )
                )

    add(0, books, True)

    def advance(front, corner):
        delta = {h: {} for h in homes}
        for h in homes:
            for j in order(adj[h]):
                for k in order(front[h]):
                    a = k[0]
                    if corner and a not in at[j]:
                        continue
                    x = front[h][k]
                    if corner:
                        x = transport(x, F[h, a], F[j, a])
                    if receive(books[j], k, x):
                        delta[j][k] = x
        return delta

    front = {h: dict(b) for h, b in books.items()}
    for wave in (1, 2):
        front = advance(front, True)
        add(wave, front, True)
    # Export each local archive into the comparison alphabet, only after
    # the two contact rounds. No central result or recipient list is sent.
    books = {
        h: {k: transport(x, F[h, k[0]], ports) for k, x in b.items()}
        for h, b in books.items()
    }
    front = {h: dict(b) for h, b in books.items()}
    while any(front.values()):
        front = advance(front, False)
        wave += 1
        add(wave, front, False)
    assert used == {
        k
        for k, (hs, ws) in readings.items()
        if rechart(ws[0], F[hs[0], k[0]], ports)
        != rechart(ws[1], F[hs[1], k[0]], ports)
    }
    return readings, history
