"""Two independent readers, each limited to one interior home and its direct copies."""

from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import four, four_replay, odds_trial


BLOCKS = [(i, arm) for i in (0, 1) for arm in four.ARMS[:2+i]]


def read(book, peer, end, near):
    own = [entry.reply.page for entry in book[:-1]]
    across = odds_trial.pages(book, peer)
    endpoint = odds_trial.pages(book, end)
    a, b = (own, across) if near else (across, own)
    check(a[2].q == b[2].q and a[2].q in (2, 4, 11))
    x, y = a[2].w, b[2].w
    outside = own[0].x*endpoint[0].x
    local = outside*endpoint[2].w
    p, q = (local, b[3].w) if near else (a[3].w, local)
    middle = a[1].x*b[1].x
    left = outside if near else a[4].w
    joint = p*x*y*q
    quiet = (p, x, y, q, p*x, y*q, middle*x*y, joint, middle*joint)
    fresh = []
    if len(own) == 12:
        for t in (3, 7):
            if near:
                lam, tau = b[t+3].w, b[t+4].w
                product = endpoint[t+2].x*endpoint[t+3].w
            else:
                lam, tau = outside*endpoint[t].w, outside*endpoint[t-1].x
                product = a[t+4].w
            gamma, beta = b[t].x, b[t+1].w
            delta, chi = a[t+1].x, a[t+2].w
            total = left*middle*product*delta*gamma
            fresh.extend((tau*lam, gamma*beta, gamma*lam*beta, delta*chi, delta*middle*beta*chi,
                          product, product*left*chi, total*lam, total*tau))
    return a[2].q, quiet, tuple(fresh)


def collect(level, arm):
    start = 19170000+9000*(3*level+four.ARMS.index(arm))
    size = 270 if level else 108
    paths = four.paths(level)
    sha = sha256()
    counts = Counter()
    for seed in range(start, start+size):
        books = four.settle(level, seed, seed % 3, arm)
        if seed == start:
            for order in range(3):
                check(books == four.settle(level, seed, order, arm))
        four_replay.inspect(level, seed, arm, books)
        sha.update(bytes.fromhex(digest(books)))
        first, last = [{h: v for row in log for h, v in row.new} for log in (books[0], books[-1])]
        check(len(first) == len(books) and first == last)
        for a, b, c, d in paths:
            q, quiet, fresh = read(books[b], c, a, True)
            check((q, quiet, fresh) == read(books[c], b, d, False))
            counts.update((q, i, v) for i, v in enumerate(quiet))
            counts.update((0, i, v) for i, v in enumerate(fresh))

    def cells(q):
        return [[counts[q, i, s] for s in (-1, 1)] for i in range(9 if q else 18*level)]

    return dict(start=start, size=size, arm=arm, homes=len(books), paths=len(paths),
                atlas=network.levels()[level][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(), X=cells(2), Y=cells(4), Z=cells(11), fresh=cells(0))


if __name__ == "__main__":
    print(json.dumps([collect(*args) for args in BLOCKS], indent=2))
