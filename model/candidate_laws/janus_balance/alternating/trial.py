"""Audit two simultaneous traversals, one directed page at a time."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from random import Random

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit, four_replay, odds, return_rule, sign_channel
from ..exact import ROOT
from . import law

POLES = tuple((5*ROOT-5)/40 if k in (1, network.opp[1]) else (5-ROOT)/40
              for k in range(12))
SCORES = ("open_low", "open_high", "minus_low", "minus_high",
          "pair_low", "pair_high", "axis", "face", "cancel")


@cache
def signed_port(q, sign=1):
    """The 24 fixed choices of axis and sign. No readings or draws are cached."""
    return tuple(sign*z for z in return_rule.port(q))


def reflect(v):
    a, b = signed_port(0), signed_port(1)
    k = (v[0]-v[1])/(1-ROOT/5)
    return tuple(x-k*(y-z) for x, y, z in zip(v, a, b, strict=True))


@cache
def update(v, sign, forward):
    if forward:
        return reflect(return_rule.update(v, sign))
    return return_rule.update(reflect(v), sign)


@cache
def probabilities(v, sharp, q, turned=False):
    target = signed_port(q) if sharp else return_rule.M
    mean = return_rule.inner(v, target)
    if turned:
        check(sharp)
        axis = return_rule.M
        mean = 2*return_rule.inner(axis, target)*return_rule.inner(v, axis)/return_rule.D-mean
    p = (1+mean)/2
    table = sign_channel.compile_reply(p, limit=19 if turned else 13)
    weights = sign_channel.counts(len(table)-1)
    check(sum(x*y for x, y in zip(weights, table, strict=True)) == p)
    check(len(table) <= (20 if turned else (14 if sharp else 3)))
    return table


def product(table, source):
    positives = 0
    for _ in table[1:]:
        pole = audit.sample(POLES, source)
        a = pole == 0 or pole in network.frames.R[0]
        b = pole == 1 or pole in network.frames.R[1]
        positives += a == b
    chance = table[positives]
    return 1-2*int(source.randrange(chance.denominator) >= chance.numerator)


def inspect(level, seed, books):
    near, distances, end = audit.shells(level)
    replies = {}
    for origin, partner in enumerate(odds.partners(level)):
        check(partner in near[origin] and odds.partners(level)[partner] == origin)
        h, j = origin, partner
        v, sharp = signed_port(1), False
        for r in range(end+1):
            rng = Random(f"Janus alternating/{level}/{seed}/{h}/{r}")
            q = rng.randrange(12) if sharp else 0
            x = 1 if rng.getrandbits(1) else -1
            w = product(probabilities(v, sharp, q), rng)
            check((h, r) not in replies)
            replies[h, r] = j, (q, 1 if sharp else -1), (x, q, x*w, w)
            if sharp:
                v = signed_port(q, w)
                sharp = False
            else:
                v, sharp = update(v, w, h < j), x > 0
            h, j = j, h
    check(len(replies) == len(near)*(end+1))
    four_replay.verify(books, near, distances, end, replies, lambda *_: check(False))


def reports(book, peer, own_first):
    for r, entry in enumerate(book[:-1]):
        yield entry.reply if own_first == (r % 2 == 0) else dict(book[r+1].received)[peer]


def scores(chain, low):
    a, b, c = chain[:3]
    side = "low" if low else "high"
    yield "open_"+side, a.page.w
    if b.request[1] > 0:
        q = b.page.q
        if a.page.w < 0 and q in (10, network.opp[10]):
            yield "minus_"+side, b.page.w if q == 10 else -b.page.w
        return
    yield "pair_"+side, a.page.w*b.page.w
    if c.request[1] < 0:
        return
    k = a.page.w+b.page.w
    q, w = c.page.q, c.page.w
    if q not in return_rule.PORTS:
        q, w = network.opp[q], -w
    if k == 2:
        if q == 1:
            yield "axis", w
        if q in (0, 1, 5):
            yield "face", w
    if not k and q == 1:
        yield "cancel", w


def collect():
    first, size = 23400000, 256
    sha = sha256()
    counts = Counter()
    for seed in range(first, first+size):
        books = law.settle(1, seed, seed % 3)
        if seed == first:
            for order in range(3):
                check(books == law.settle(1, seed, order))
        inspect(1, seed, books)
        sha.update(bytes.fromhex(digest(books)))
        for h, j in enumerate(odds.partners(1)):
            chain = list(reports(books[h], j, True))
            check(chain == list(reports(books[j], h, False)))
            counts.update(scores(chain, h < j))
    return dict(first=first, size=size, homes=80,
                atlas=network.levels()[1][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(),
                scores={key: [counts[key, -1], counts[key, 1]] for key in SCORES})


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
