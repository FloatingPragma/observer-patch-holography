"""Audit the two hands from the opposite ends of every directed launch."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from random import Random

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit, four_replay, return_rule, sign_channel
from . import echo, trial

START = (39100000, 39200000)
SIZE = (2048, 512)


def shift(v, places):
    """Advance the five ring readings, holding port zero fixed."""
    return (v[0],) + tuple(v[1+(k-places) % 5] for k in range(5))


@cache
def table(v, weak, port, sense):
    axis = return_rule.M if weak else trial.signed_port(port)
    p = (1+sense*return_rule.inner(axis, v))/2
    rule = sign_channel.compile_reply(p)
    check(sum(x*y for x, y in zip(rule, sign_channel.counts(len(rule)-1), strict=True)) == p)
    return rule


def replay(level, seed, near, end):
    """Follow one launch at a time. Work in a fixed frame for a whole pair."""
    words = {(h, r): [None]*3 for h in range(len(near)) for r in range(end+1)}
    stop = (4, 8)[level]
    for start, neighbours in enumerate(near):
        for peer in neighbours:
            h, j = start, peer
            hand = int(h > j)
            v = trial.signed_port(1)
            live = True
            last = None
            for r in range(end+1):
                source = Random(f"Janus echo/{level}/{seed}/{h}/{j}/{r}")
                weak = live and r < stop
                if weak:
                    offset = (1+hand) if r % 4 >= 2 else 0
                    if r % 2 == 0:
                        v = shift(v, -offset)
                    sense = (-1)**r
                    q = ((5, 6, 1, 2), (5, 6, 7, 4))[hand][r % 4]
                else:
                    sense = 1
                    q = last
                    if r == stop:
                        q = 1
                        if level == 0 and not source.getrandbits(1):
                            q = ((0, 10, 11), (2, 4, 11))[hand][source.randrange(3)]
                x = 1 if source.getrandbits(1) else -1
                w = trial.product(table(v, weak, q, sense), source)
                slot = near[h].index(j)
                check(words[h, r][slot] is None)
                words[h, r][slot] = j, (q, -1 if weak else 1), (x, q, x*w, w)
                if weak:
                    # In this chart the reverse is another forward map with
                    # the observed sign negated. Use the conditional table.
                    v = trial.update(v, sense*w, True)
                    if r % 2:
                        live = first == w
                        v = shift(v, offset)
                    else:
                        first = w
                if not weak or not live:
                    v = trial.signed_port(q, w)
                last = q
                h, j = j, h
    return {key: tuple(value) for key, value in words.items()}


def chain(book, h, j, launch):
    """Only direct receipts and the observer's own outgoing words."""
    for r, entry in enumerate(book[:-1]):
        if launch == (r % 2 == 0):
            reply, = (p for p in entry.reply if p.peer == j)
        else:
            reply, = (p for p in dict(book[r+1].received)[j] if p.peer == h)
        yield reply.request, reply.page


def inspect(level, seed, books, counts):
    near, distances, end = audit.shells(level)
    four_replay.verify(books, near, distances, end, replay(level, seed, near, end),
                       lambda *_: check(False))
    stop = 4*(level+1)
    for h, row in enumerate(near):
        for j in row:
            own = list(chain(books[h], h, j, True))
            check(own == list(chain(books[j], j, h, False)))
            name = "X" if h < j else "Y"
            pairs = 0
            for k in range(0, stop, 2):
                check(own[k][0][1] == own[k+1][0][1] == -1)
                if own[k][1].w != own[k+1][1].w:
                    break
                pairs += 1
            counts[name, "pairs", pairs] += 1
            request, page = own[stop]
            check(request == (page.q, 1))
            if 2*pairs == stop:
                counts[name, page.q, page.w] += 1


def collect(level, part):
    check(level in (0, 1) and part in range(4))
    size = SIZE[level]//4
    first = START[level]+part*size
    sha = sha256()
    counts = Counter()
    for seed in range(first, first+size):
        books = echo.settle(level, seed, seed % 3)
        if seed == START[level]:
            for order in range(3):
                check(books == echo.settle(level, seed, order))
        inspect(level, seed, books, counts)
        sha.update(bytes.fromhex(digest(books)))
    result = dict(level=level, first=first, size=size, sha256=sha.hexdigest(),
                  atlas=network.levels()[level][1].mesh[0]["native_sha256"])
    for hand in ("X", "Y"):
        result[hand] = dict(
            pairs=[counts[hand, "pairs", n] for n in range(2*level+3)],
            probes={str(k): [counts[hand, k, w] for w in (-1, 1)] for k in network.ports
                    if counts[hand, k, -1]+counts[hand, k, 1]})
    return result


if __name__ == "__main__":
    print(json.dumps([collect(level, part) for level in (0, 1) for part in range(4)], indent=2))
