"""Distinguish two endpoint frames from a response per contact on fresh books."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from math import prod

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit
from ..exact import Q
from . import drive_trial, law, pair_trial, route_trial, routed

T = law.mix(1, law.transport(law.direction(1), True), -law.G/law.D, law.M)
C = law.inner(T, T)/6


@cache
def cycles():
    """Each simple eight-cycle, least address first and one direction only."""
    near = audit.shells(0)[0]

    def visit(path):
        start, last = path[0], path[-1]
        if len(path) == 8:
            if start in near[last] and path[1] < last:
                yield tuple(zip(path, path[1:]+path[:1], strict=True))
            return
        for other in near[last]:
            if other > start and other not in path:
                yield from visit(path+(other,))

    return tuple(loop for h in range(len(near)) for loop in visit((h,)))


@cache
def projection(q):
    return law.inner(law.direction(q), T)


def weights(opening):
    """No opening products or common flips enter this selection."""
    z = {(h, j): 1-2*(v ^ opening[j, h]) for (h, j), v in opening.items()}
    counts = Counter()
    for loop in cycles():
        if prod(z[e] for e in loop) < 0:
            for h, j in loop:
                counts[h, j] += 1
                counts[j, h] += 1
    return counts, z


def read(books):
    near = audit.shells(0)[0]
    opening = pair_trial.measurements(books, near, 0)
    counts, z = weights(opening)
    blocks = Counter()
    total = squares = signed = 0
    score = Q()
    for (h, j), n in counts.items():
        total += n
        squares += n*n
        signed += z[h, j]*n
        blocks[h] += n
        k = near[j][near[j].index(h)-1]
        reply = route_trial.emission(books, (j, k), 1)
        if reply.request[1] > 0:
            score += n*z[h, j]*projection(reply.page.q)*reply.page.w
    return total, squares, signed, max(blocks.values(), default=0), score


def collect(arm, batch):
    first = (23900000 if arm == "turn" else 23910000)+256*batch
    sha = sha256()
    total = squares = signed = largest = 0
    score = Q()
    for seed in range(first, first+256):
        books = routed.settle(0, seed, seed % 3, drive=arm)
        if seed == first:
            for order in range(3):
                check(books == routed.settle(0, seed, order, drive=arm))
        drive_trial.verify(0, seed, books, arm)
        sha.update(bytes.fromhex(digest(books)))
        n, sq, control, block, reading = read(books)
        total += n
        squares += sq
        signed += control
        largest = max(largest, block)
        score += reading
    return dict(first=first, sha256=sha.hexdigest(), weight=total, squares=squares,
                signed=signed, largest=largest, score=score.coefficients())


def collect_all():
    return dict(atlas=network.levels()[0][1].mesh[0]["native_sha256"],
                arms={arm: [collect(arm, j) for j in range(8)]
                      for arm in ("turn", "settings")})


if __name__ == "__main__":
    print(json.dumps(collect_all(), indent=2))
