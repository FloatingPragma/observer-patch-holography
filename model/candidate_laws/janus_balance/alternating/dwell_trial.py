"""Reconstruct the answer time directly from the independent reference trials."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit, four_replay, odds
from . import dwell, trial, wait_replay


def schedule(level, seed, near, end):
    rows = {}
    links = odds.partners(level)

    def source(h, r, k):
        return Random(f"Janus dwell/{level}/{seed}/{h}/{r}/{k}")

    def control(h, r):
        i = near[h].index(links[h])
        sides = (i-2) % 3, (i-1) % 3
        return [wait_replay.ordinary(source(h, r, k), 0, 1) for k in sides]

    def advances(words):
        low, high = sorted(words)
        return low[0] == high[0] or high[3] > 0

    for a, b in enumerate(links):
        if a >= b:
            continue
        x = wait_replay.ordinary(source(a, 0, near[a].index(b)), 0, 0)[0]
        reflect = 2+int(advances(control(b, 1)))
        for h, start, stop, mark in ((a, 0, reflect+1, 0),
                                     (b, 1 if x > 0 else reflect, reflect, reflect)):
            n = sum(advances(control(h, r)) for r in range(start, stop))
            i = near[h].index(links[h])
            for r in range(end+1):
                tag = 0 if r == mark else 3
                word = [None]*3
                word[i] = wait_replay.ordinary(source(h, r, i), tag, tag)
                for hand, k in enumerate(((i-2) % 3, (i-1) % 3)):
                    rng = source(h, r, k)
                    if r < stop:
                        word[k] = wait_replay.ordinary(rng, 0, 1)
                    elif r == stop:
                        q = (0, 1, 7, 10, 11, 5)[rng.randrange(6)]
                        mask = 1 if rng.getrandbits(1) else -1
                        w = trial.product(wait_replay.table(hand, n, q), rng)
                        word[k] = mask, q, mask*w, w
                    else:
                        _, q, _, w = rows[h, r-1][k]
                        word[k] = wait_replay.ordinary(rng, network.pole(q, w), q)
                rows[h, r] = tuple(word)
    return rows


def marks(book, peer, slot):
    return [(r, page) for r, entry in enumerate(book[1:], 1)
            if (page := dict(entry.received)[peer][slot]).q == 0]


def report(book, slot, r):
    pages = book[r].reply
    ports = [network.pole(pages[k].q, pages[k].w) for k in ((slot+1) % 3, (slot+2) % 3)]
    return ports[0]*12+ports[1]


def inspect(level, seed, books, counts):
    near, distances, end = audit.shells(level)
    four_replay.verify(books, near, distances, end, schedule(level, seed, near, end),
                       lambda *_: check(False))
    for a, b in enumerate(odds.partners(level)):
        if a < b:
            i, j = near[a].index(b), near[b].index(a)
            (received, launch), = marks(books[b], a, i)
            (returned, reflection), = marks(books[a], b, j)
            (sent, pulse), = [(r, t.reply[i]) for r, t in enumerate(books[a][:-1])
                              if t.reply[i].q == 0]
            (answered, echo), = [(r, t.reply[j]) for r, t in enumerate(books[b][:-1])
                                 if t.reply[j].q == 0]
            check(sent+1 == received and launch == pulse)
            check(answered+1 == returned and reflection == echo)
            counts[launch.x, report(books[a], i, returned),
                   report(books[b], j, answered)] += 1


def collect(level, counts):
    first, size = ((39500000, 1536), (39600000, 128))[level]
    sha = sha256()
    for seed in range(first, first+size):
        books = dwell.settle(level, seed, seed % 3)
        if seed == first:
            for order in range(3):
                check(books == dwell.settle(level, seed, order))
        inspect(level, seed, books, counts)
        sha.update(bytes.fromhex(digest(books)))
    return dict(level=level, first=first, size=size, sha256=sha.hexdigest(),
                atlas=network.levels()[level][1].mesh[0]["native_sha256"])


if __name__ == "__main__":
    from .dwell_reader import summary

    totals = Counter()
    print(json.dumps([collect(level, totals) for level in (0, 1)], indent=2))
    print(summary(totals))
