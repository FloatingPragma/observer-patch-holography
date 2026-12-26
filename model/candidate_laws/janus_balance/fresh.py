"""One fresh sharp comparison, chosen independently after the two signed replies."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, law, odds, odds_trial

AXES = (0, 1, 5, 7, 10, 11)
FACE = AXES[:3]


def settle(seed, order):
    def setting(h, r, old, heard):
        if r % 3 == 2:
            return None, None
        p = network.pole(old.page.q, old.page.w) if r else 1
        axis = network.frames.R[p][0]
        if r % 3 == 1:
            j = odds.partners(1)[h]
            if (h > j) == (r % 6 == 1):
                ring = network.frames.R[axis]
                delta = old.page.w - heard[j].page.w
                axis = ring[(ring.index(p)+delta) % 5]
        return (axis, 1), None

    return law.run(1, seed, (1,)*80, setting, order)


def inspect(seed, books):
    def recover(h, r, book):
        pair, stage = divmod(r, 3)
        if stage == 2:
            return None, None
        p = 1
        if r:
            prev = book[r-1].reply.page
            p = prev.q if prev.w > 0 else network.opp[prev.q]
        q = network.frames.R[p][0]
        j = odds.partners(1)[h]
        if stage and sorted((h, j))[pair % 2] == j:
            sign = dict(book[r].received)[j].page.w
            ring = network.frames.R[q]
            q = p if sign == prev.w else ring[(ring.index(p)-2*sign) % 5]
        return (q, 1), None

    audit.independent(1, seed, (1,)*80, books, protocol=recover)


@cache
def frame(axis):
    rot, = (r for r in network.frames.turns
            if r[0] == axis and r[1] == network.frames.R[axis][0])
    return tuple(rot)


def readout(orientation, page):
    q = frame(orientation).index(page.q)
    return (q, page.w) if q in AXES else (network.opp[q], -page.w)


def read(book, peer, starts):
    local = [entry.reply.page for entry in book[:-1]]
    remote = odds_trial.pages(book, peer)
    check(len(local) == len(remote) == 12)
    for k in range(0, 12, 3):
        a, b = (local, remote) if starts else (remote, local)
        s, z, t = a[k].w, b[k].w, b[k+1].w
        p = network.pole(b[k+1].q, t)
        aligned = network.pole(p, s*t*z)
        yield s, t, readout(aligned, b[k+2]), readout(p, b[k+2])
        starts = not starts


def collect():
    first, size = 23300000, 384
    sha = sha256()
    counts = Counter()
    for seed in range(first, first+size):
        books = settle(seed, seed % 3)
        if seed == first:
            for order in range(3):
                check(books == settle(seed, order))
        inspect(seed, books)
        sha.update(bytes.fromhex(digest(books)))
        for h, j in enumerate(odds.partners(1)):
            if h < j:
                sample = list(read(books[h], j, True))
                check(sample == list(read(books[j], h, False)))
                for s, t, aligned, control in sample:
                    counts["all", t] += 1
                    if s == 1:
                        counts["positive", t] += 1
                    for index, (axis, sign) in enumerate((aligned, control)):
                        counts[s+s*t, index, axis, sign] += 1

    def tally(*key):
        return [counts[key+(v,)] for v in (-1, 1)]

    return dict(first=first, size=size, homes=80, axes=list(AXES),
                atlas=network.levels()[1][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(), total=tally("all"), positive=tally("positive"),
                groups=[[[tally(k, j, a) for a in AXES] for j in (0, 1)] for k in (-2, 0, 2)])


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
