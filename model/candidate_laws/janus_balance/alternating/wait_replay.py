"""Reconstruct the books from pole cuts and the conditional table."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from random import Random

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit, four_replay, return_rule, sign_channel
from ..exact import ROOT
from . import echo_trial, trial, waiting


@cache
def response(hand, n):
    if n == 0:
        return trial.signed_port(1)
    reverse = n % 2 == 0
    shift = hand+1 if reverse else 0
    v = echo_trial.shift(response(hand, n-1), -shift)
    # Average the two normalized conditional replies with their actual weights.
    m = return_rule.inner(v, return_rule.M)
    a, b = (trial.update(v, s, not reverse) for s in (1, -1))
    rate = (15+ROOT)/20
    step = tuple(((1+m)*i/2+(1-m)*j/2-(1-rate)*k)/rate
                 for i, j, k in zip(a, b, v, strict=True))
    return echo_trial.shift(step, shift)


@cache
def table(hand, n, q):
    v = response(hand, n)
    p = (1+return_rule.inner(v, trial.signed_port(q)))/2
    rule = sign_channel.compile_reply(p, limit=15)
    check(sum(x*y for x, y in zip(rule, sign_channel.counts(len(rule)-1), strict=True)) == p)
    return rule


@cache
def poles(q):
    return tuple((5*ROOT-5)/40 if k in (q, network.opp[q]) else (5-ROOT)/40
                 for k in network.ports)


def ordinary(rng, p, q):
    u = audit.sample(poles(q), rng)
    x, y = (1 if u == k or u in network.frames.R[k] else -1 for k in (p, q))
    return x, q, y, x*y


def repeat(level, seed, near, end):
    rows = {(h, r): [None]*3 for h in range(len(near)) for r in range(end+1)}
    stop = (4, 8)[level]
    for h, neighbours in enumerate(near):
        for j in neighbours:
            if j < h:
                continue
            n = 0
            for r in range(end+1):
                signs = []
                for hand, (a, b) in enumerate(((h, j), (j, h))):
                    rng = Random(f"Janus wait/{level}/{seed}/{a}/{b}/{r}")
                    slot = near[a].index(b)
                    if r < stop:
                        page = ordinary(rng, 0, 1)
                        signs.append((page[0], page[3]))
                    elif r == stop:
                        q = (0, 1, 7, 10, 11, 5)[rng.randrange(6)]
                        x = 1 if rng.getrandbits(1) else -1
                        w = trial.product(table(hand, n, q), rng)
                        page = (x, q, x*w, w)
                    else:
                        _, q, _, w = rows[a, r-1][slot]
                        page = ordinary(rng, q if w > 0 else network.opp[q], q)
                    rows[a, r][slot] = page
                if r < stop:
                    (x, w), (y, z) = sorted(signs)
                    n += x == y or z == 1
    return {key: tuple(value) for key, value in rows.items()}


def read(book, own, other, peer, stop):
    def pair(r):
        return book[r].reply[own], dict(book[r+1].received)[peer][other]

    total = sum(waiting.active(*pair(r)) for r in range(stop))
    x, y = pair(stop)
    return total, network.pole(x.q, x.w), network.pole(y.q, y.w)


def inspect(level, seed, books, counts):
    near, distances, end = audit.shells(level)
    four_replay.verify(books, near, distances, end, repeat(level, seed, near, end),
                       lambda *_: check(False))
    stop = 4*(level+1)
    for h, row in enumerate(near):
        for i, j in enumerate(row):
            if h < j:
                k = near[j].index(h)
                n, x, y = read(books[h], i, k, j, stop)
                check((n, y, x) == read(books[j], k, i, h, stop))
                counts[n, x, y] += 1


def collect(level):
    first, size = ((39300000, 512), (39400000, 192))[level]
    sha = sha256()
    counts = Counter()
    for seed in range(first, first+size):
        books = waiting.settle(level, seed, seed % 3)
        if seed == first:
            for order in range(3):
                check(books == waiting.settle(level, seed, order))
        inspect(level, seed, books, counts)
        sha.update(bytes.fromhex(digest(books)))
    return dict(level=level, first=first, size=size, sha256=sha.hexdigest(),
                atlas=network.levels()[level][1].mesh[0]["native_sha256"],
                counts=[[[counts[n, x, y] for y in range(12)] for x in range(12)]
                        for n in range(4*(level+1)+1)])


if __name__ == "__main__":
    print(json.dumps([collect(0), collect(1)]))
