"""Two ordinary sharp requests per home, with no reset between comparisons."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, four_replay, law, odds, odds_trial


def settle(seed, order):
    partner = odds.partners(1)

    def question(h, r, old, heard):
        p = network.pole(old.page.q, old.page.w) if r else 1
        axis = network.frames.R[p][0]
        if r % 2:
            j = partner[h]
            if (h > j) == (r % 4 == 1):
                ring = network.frames.R[axis]
                delta = old.page.w - heard[j].page.w
                axis = ring[(ring.index(p)+delta) % 5]
        return (axis, 1), None

    return law.run(1, seed, (1,)*80, question, order)


def inspect(seed, books):
    """Derive both partners' requests from the replay, before checking their books."""
    near, distances, end = audit.shells(1)
    check(end == 11)
    replies = {}
    ports = [1]*80
    for r in range(end+1):
        for h, j in enumerate(odds.partners(1)):
            check(j in near[h] and odds.partners(1)[j] == h)
            p = ports[h]
            q = network.frames.R[p][0]
            responder = (max(h, j), min(h, j))[(r//2) % 2]
            if r % 2 and responder == h:
                s = replies[j, r-1][2][-1]
                z = replies[h, r-1][2][-1]
                ring = list(network.frames.R[q])
                k = ring.index(p)
                q = p if s == z else ring[(k+2*z) % 5]
                check(q == p if s == z else network.side(p, q) == -1 and q != network.opp[p])
            replies[h, r] = four_replay.reply(seed, h, r, near[h], p, q)
            ports[h] = network.pole(q, replies[h, r][2][-1])
    four_replay.verify(books, near, distances, end, replies, lambda *_: check(False))


def read(book, peer, starts):
    local = [entry.reply.page for entry in book[:-1]]
    remote = odds_trial.pages(book, peer)
    for k in range(0, 12, 2):
        a, b = (local, remote) if starts else (remote, local)
        first = a[k].w
        second = first*b[k+1].w
        yield first, second, second*b[k].w
        starts = not starts


def collect():
    first, size = 23200000, 128
    sha = sha256()
    counts = Counter()
    swapped = 0
    for seed in range(first, first+size):
        books = settle(seed, seed % 3)
        if seed == first:
            for order in range(3):
                check(books == settle(seed, order))
        inspect(seed, books)
        sha.update(bytes.fromhex(digest(books)))
        for h, j in enumerate(odds.partners(1)):
            if h < j:
                triples = list(read(books[h], j, True))
                check(triples == list(read(books[j], h, False)))
                counts.update(triples)
                for k, (a, b, _) in enumerate(triples):
                    swapped += int(a != b and triples[k ^ 1][2] == -1)
    return dict(first=first, size=size, homes=80,
                atlas=network.levels()[1][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(),
                triples=[counts[t] for t in product((-1, 1), repeat=3)],
                swapped=swapped)


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
