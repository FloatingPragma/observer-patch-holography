"""Compare predictions only after reading both complete origin lists."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from random import Random

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, joint, law, menu
from .exact import Q


def independent_reply(p, q, seed, h, r, row):
    rng = Random(f"Janus paired signs/{seed}/{h}/{r}")
    peer = row[rng.randrange(3)]
    return peer, law.JOINT, independent_page(p, q, rng)


def independent_page(p, q, rng):
    return opening(p, q, rng)[0]


def opening(p, q, rng):
    use_two = audit.sample((1-joint.DOUBLE, joint.DOUBLE), rng)
    if use_two:
        a, b = joint.PAIRS[rng.randrange(15)]
        region = [v for v in network.ports if all(network.side(q, u) == network.side(v, u)
                                                   for u in (a, b))]
        # Two compatible vertices remain in either cell size.
        options = [v for v in region if all(w == v or w in network.frames.R[v] for w in region)]
        check(len(options) == 2)
        w = options[rng.randrange(2)]
    else:
        u = menu.AXES[rng.randrange(6)]
        w = u if q == u or u in network.frames.R[q] else network.opp[u]
    v = joint.TURNS[rng.randrange(4)][w]
    sign = 1 if p == v or p in network.frames.R[v] else -1
    tag = next(i for i, t in enumerate(joint.TURNS) if t[w] == (v if sign < 0 else network.opp[v]))
    x = sign if rng.getrandbits(1) else -sign
    return (x, tag, x, 1), sign, (a, b) if use_two else (u,)


def verify(level, seed, inputs, books, control):
    if control:
        def protocol(h, r, book):
            return joint.question(r, inputs[h][1], book[r-1].reply if r else None)

        audit.independent(level, seed, [p for p, _ in inputs], books, protocol=protocol)
        return
    near, dist, end = audit.shells(level)
    for h, log in enumerate(books):
        check(len(log) == end+2)
        for r, entry in enumerate(log):
            inbound = tuple((j, books[j][r-1].reply) for j in near[h]) if r else ()
            copies = tuple((k, books[k][0].reply) for k in range(len(near)) if dist[h][k] == r)
            check(entry.tick == r and entry.received == inbound and entry.new == copies)
            if r > end:
                check(entry.reply is None)
            elif r < 2:
                p, q = inputs[h] if not r else (tag, joint.reset(tag))
                expected = independent_reply(p, q, seed, h, r, near[h])
                check(entry.reply == expected)
                tag = expected[2][1]
            else:
                p = network.pole(log[r-1].reply.page.q, log[r-1].reply.page.w)
                rng = Random(f"Janus balance/{seed}/{h}/{r}")
                peer = near[h][rng.randrange(3)]
                request = (rng.randrange(12), 1)
                m = menu.sharp(request[0])
                k = audit.sample(m.masses, rng)
                x = network.side(p, menu.AXES[k])*(1 if rng.getrandbits(64) & 1 else -1)
                w = network.side(p, menu.AXES[k])*network.side(request[0], menu.AXES[k])
                check(entry.reply == (peer, request, (x, request[0], x*w, w)))


def read(books):
    def opening(log):
        result = {h: reply.page.q for entry in log for h, reply in entry.new}
        return tuple(result[h] for h in range(len(books)))

    labels = opening(books[0])
    check(labels == opening(books[-1]))
    repeats = []
    for h, log in enumerate(books):
        peer = log[1].reply.peer
        repeats.append(dict(books[peer][2].received)[h].page.q)
    return labels, repeats


def cycle(level, control):
    size = network.levels()[level][0].n_homes
    tables = []
    for h in range(size):
        table = list(product(network.ports, repeat=2))
        Random(f"Janus pair assignment/{level}/{h}").shuffle(table)
        tables.append(table)
    start = 16800000+level*1000+10000*control
    sha = sha256()
    repeats, score = 0, Q()
    outcomes = Counter()
    for j, inputs in enumerate(zip(*tables, strict=True)):
        seed = start+j
        books = joint.settle(level, seed, inputs, seed % 3, control=control)
        if not j:
            for order in range(3):
                check(books == joint.settle(level, seed, inputs, order, control=control))
        verify(level, seed, inputs, books, control)
        sha.update(bytes.fromhex(digest(books)))
        first, second = read(books)
        for (p, q), a, b in zip(inputs, first, second, strict=True):
            check(p != joint.TURNS[a][q])
            score -= menu.dot(p, joint.TURNS[a][q])
            repeats += a == b
            outcomes[a] += 1
    n = 144*size
    mean = float(score.a+sqrt(5)*score.b)/n
    radius = sqrt(2*log(320)/n)
    check(abs(mean-1/3) <= radius and abs(repeats/n-0.5) <= radius/2)
    return dict(control=control, homes=size, start=start, count=n, sha256=sha.hexdigest(),
                tags=[outcomes[j] for j in range(4)], score=score.coefficients(), repeats=repeats)


if __name__ == "__main__":
    print(json.dumps([cycle(level, control) for level in (0, 1) for control in (False, True)], indent=2))
