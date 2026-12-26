"""Two transfer clocks with no path or excess count in the score."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from math import sqrt
from typing import NamedTuple

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit
from . import law, route_trial, routed

RATE = (3+sqrt(33))/12
EARLY = (RATE**3-RATE**7)/(RATE-RATE**7)
LENGTHS = (2, 3, 4, 8)


@cache
def component(p):
    u = law.inner(law.direction(p), law.M)
    return float(u.a)+sqrt(5)*float(u.b)


class Reading(NamedTuple):
    orientation: int
    weak: bool
    port: int
    product: int


def score(p, received):
    """Integer bins. The signed sharp port has absorbed the source sign."""
    sign = 1 if component(p) > 0 else -1
    w = sign*received.product
    if received.weak:
        return int(w > 0), received.orientation
    return 2+network.pole(received.port, w), -2*received.orientation


def means(row):
    counts, signed = row
    n = sum(counts)
    sharp = sum(component(i)*count for i, count in enumerate(counts[2:]))
    return (counts[1]-counts[0]+sharp/RATE)/n, signed/n


def mixture(a, b):
    return tuple(EARLY*x+(1-EARLY)*y for x, y in zip(a, b, strict=True))


@cache
def matching():
    near, distances, _ = audit.shells(1)
    pairs = {}
    for h, row in enumerate(near):
        for j in row:
            a, b = h, j
            ends = []
            for t in range(1, max(LENGTHS)+1):
                turn = 1 if t % 2 else -1
                a, b = b, near[b][(near[b].index(a)+turn) % 3]
                if t in LENGTHS:
                    check(distances[h][a] == t)
                    ends.append((a, b))
            pairs[h, j] = ends
    for target in zip(*pairs.values(), strict=True):
        check(set(target) == set(pairs))
    return pairs


def read(books, arc, position):
    h, j = arc
    issued = books[h][position].reply
    check(issued == dict(books[j][position+1].received)[h])
    item, = (packet for packet in issued if packet.reply.peer == j)
    page = item.reply.page
    return Reading(item.origin_port[1], item.reply.request[1] < 0, page.q, page.w)


def collect(extra_reader=None):
    first, size = 23600000, 192
    sha = sha256()
    counts = Counter()
    for seed in range(first, first+size):
        books = routed.settle(1, seed, seed % 3)
        if seed == first:
            for order in range(3):
                check(books == routed.settle(1, seed, order))
        route_trial.inspect(1, seed, books)
        sha.update(bytes.fromhex(digest(books)))
        for start, targets in matching().items():
            opening = read(books, start, 1)
            if opening.weak:
                continue
            p = network.pole(opening.port, opening.product)
            if extra_reader is not None:
                extra_reader.observe(books, p, targets)
            for h, target in zip(LENGTHS, targets, strict=True):
                key, second = score(p, read(books, target, 1+h))
                counts[h, key] += 1
                counts[h, "second"] += second
    return dict(first=first, size=size, homes=80, transfers=list(LENGTHS),
                atlas=network.levels()[1][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(),
                rows=[[[counts[h, k] for k in range(14)], counts[h, "second"]] for h in LENGTHS])


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
