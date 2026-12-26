"""Audit the driven comparisons and read a source at a fixed sharp question."""

from collections import Counter
from functools import cache
from hashlib import sha256
import json
from random import Random

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit
from ..exact import Q
from . import law, pair_trial, route_trial, routed

LIMIT = 512


def verify(level, seed, books, arm):
    """Use sign bits and a common flip, reconstructing every active word."""
    near, _, end = audit.shells(level)
    earlier = {(h, j): 0 for h, row in enumerate(near) for j in row}
    loop = earlier
    pulses = {}
    turns = set()
    for t in range(end+1):
        x = pair_trial.measurements(books, near, t)
        products = {(h, p.reply.peer): int(p.reply.page.w < 0)
                    for h in range(len(near)) for p in books[h][t].reply}
        source = {(h, j): sum(products[h, k] for k in near[h] if k != j) % 2
                  for h, j in x}
        if t:
            pair_trial.check_cuts(near, loop, x)
        turns.update((h, j, t) for h, j in x if x[h, j] != x[j, h])
        y = {e: x[e] ^ source[e] for e in x}
        loop = {e: earlier[e] ^ y[e] for e in y}
        forecast = pair_trial.step(near, earlier, y)
        if t < end:
            for h, ring in enumerate(near):
                rng = Random(f"Janus comparisons/{level}/{seed}/{h}/{t+1}")
                factor = 1 if rng.getrandbits(1) else -1
                pulses[h, t+1] = [factor*(1-2*forecast[h, j]) for j in ring]
        earlier = x
    route_trial.inspect(level, seed, books, pulses=pulses,
                        turns=turns if arm == "turn" else None)


@cache
def design():
    near, distances, _ = audit.shells(0)
    check(distances[0][19] == 5)
    routes = []
    for h in (0, 19):
        for j in near[h]:
            i = near[h][(near[h].index(j)+1) % 3]
            a = near[j][(near[j].index(h)+1) % 3]
            b = near[a][(near[a].index(j)+1) % 3]
            factors = [(k, other) for home, peer in ((h, j), (j, h))
                       for k in near[home] if k != peer
                       for other in near[k] if other != home]
            routes.append((i, h, j, a, b, tuple(factors)))
    reserved = {(a, b) for _, _, _, a, b, _ in routes}
    check(len(reserved) == 6)
    for i, h, j, a, b, factors in routes:
        check(len(set(factors)) == len(factors) == 8)
        check(set(factors) & reserved == {(a, b)})
        check(all(src not in near[h] for src, _ in reserved))
        check((i, h) not in reserved)
    return routes


@cache
def means(count, q):
    v = law.responses(1, True, count)
    target = law.direction(q)
    ordinary = law.inner(v, target)
    other = 2*law.inner(law.M, v)*law.inner(law.M, target)/law.D-ordinary
    return ordinary, other


def eligible(books):
    for i, h, j, a, b, factors in design():
        second = route_trial.emission(books, (h, j), 1)
        if second.request[1] > 0 or second.page.x < 0:
            continue
        first = route_trial.emission(books, (i, h), 0)
        final = route_trial.emission(books, (j, a), 2)
        check(final.request[1] > 0)
        count = first.page.w+second.page.w
        q = final.request[0]
        ordinary, other = means(count, q)
        if abs(ordinary-other) < Q(9)/10:
            continue
        base = 1
        for arc in factors:
            page = route_trial.emission(books, arc, 0).page
            base *= page.x if arc == (a, b) else page.y
        # Both endpoints of the forecast are now fixed.
        source = route_trial.emission(books, (a, b), 0).page.w
        yield count, q, base, source, final.page.w


def collect(level, arm, extra_reader=None):
    first = (23800000 if not level else 23820000)+(10000 if arm == "settings" else 0)
    size = 32 if level else 2048
    sha = sha256()
    counts = Counter()
    used = 0
    for seed in range(first, first+size):
        books = routed.settle(level, seed, seed % 3, drive=arm)
        if seed == first:
            for order in range(3):
                check(books == routed.settle(level, seed, order, drive=arm))
        verify(level, seed, books, arm)
        if extra_reader is not None:
            extra_reader.observe(books)
        sha.update(bytes.fromhex(digest(books)))
        if not level and used < LIMIT:
            for trial in eligible(books):
                counts[trial] += 1
                used += 1
                if used == LIMIT:
                    break
    check(used == (0 if level else LIMIT))
    return dict(first=first, size=size, homes=len(books), arm=arm,
                atlas=network.levels()[level][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(),
                rows=[[*key, count] for key, count in sorted(counts.items())])


if __name__ == "__main__":
    print(json.dumps([collect(level, arm) for level in (0, 1)
                      for arm in ("turn", "settings")], separators=(",", ":")))
