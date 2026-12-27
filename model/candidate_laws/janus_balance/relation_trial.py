"""Direct peer readings, independent decision checks and scores with held questions."""

from functools import cache
from hashlib import sha256
import json
from math import log, sqrt
from random import Random

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, joint_trial, law, menu
from . import relation as rel
from .exact import Q


@cache
def relative(turn, frame):
    # The character of a proper icosahedral rotation from its twelve-port permutation.
    def mass(other):
        same = sum(x == y for x, y in zip(turn, other, strict=True))
        if same == 12:
            return Q(1)
        if same == 2:
            k = next(k for k in network.ports if turn[k] != other[k])
            sign = network.side(turn[k], other[k])
            return (3+sign*menu.ROOT)/8
        delta = [turn.index(x) for x in other]
        return Q() if all(delta[delta[i]] == i for i in network.ports) else Q(1)/4

    return tuple(mass(t) for t in rel.FRAMES[frame])


def seen(books, h, r):
    peer = books[h][r].reply.peer
    return dict(books[peer][r+1].received)[h]


def inspect(level, seed, books, product, change):
    near, dist, end = audit.shells(level)
    for h, log in enumerate(books):
        check(len(log) == end+2)
        for t, entry in enumerate(log):
            inbound = tuple((j, books[j][t-1].reply) for j in near[h]) if t else ()
            copies = tuple((k, books[k][0].reply) for k in range(len(near)) if dist[h][k] == t)
            check((entry.tick, entry.received, entry.new) == (t, inbound, copies))
            if t > end:
                check(entry.reply is None)
                continue
            if t < 2:
                frame, p, q = rel.opening(seed, h)
                if t:
                    previous = log[0].reply.page.q
                    turn = rel.FRAMES[frame][previous]
                    if change:
                        frame = (frame+1+inbound[0][1].page.q) % 15
                    p, q = previous, turn.index(network.opp[previous])
                if t and not product:
                    rng = Random(f"Janus paired signs/{seed}/{h}/{t}")
                    j = near[h][rng.randrange(3)]
                    tag = audit.sample(relative(turn, frame), rng)
                    x = 1 if rng.getrandbits(1) else -1
                    page = (x, tag, x, 1)
                else:
                    turned = rel.FRAMES[frame][0].index(p)
                    j, _, page = joint_trial.independent_reply(turned, q, seed, h, t, near[h])
                check(entry.reply == (j, rel.code(frame), page))
                continue

            tag = log[1].reply.page.q
            held = rel.FRAMES[frame][tag]
            if t == 2:
                p = tag if product else Random(f"Janus fair end/{seed}/{h}").randrange(12)
            elif t == 3:
                u = log[2].reply.page
                a = tag if product else network.pole(u.q, u.w)
                p = held.index(network.opp[a])
            else:
                last = log[t-1].reply.page
                p = network.pole(last.q, last.w)
            rng = Random(f"Janus balance/{seed}/{h}/{t}")
            peer = near[h][rng.randrange(3)]
            u = rng.randrange(12)
            k = audit.sample(menu.sharp(u).masses, rng)
            pole = menu.AXES[k]
            side = network.side(p, pole)
            x = side if rng.getrandbits(64) & 1 else -side
            w = side*network.side(u, pole)
            check(entry.reply == (peer, (u, 1), (x, u, x*w, w)))


def value(q):
    return float(q.a+sqrt(5)*q.b)


def collect(level, product, change):
    start = 16900000+level*1000+10000*product+100000*change
    options = dict(product=product, change=change)
    same, copy_excluded = 0, 0
    predicted, score = Q(), Q()
    sha = sha256()
    for seed in range(start, start+60):
        books = rel.settle(level, seed, seed % 3, **options)
        if seed == start:
            for order in range(3):
                check(books == rel.settle(level, seed, order, **options))
        inspect(level, seed, books, product, change)
        sha.update(bytes.fromhex(digest(books)))
        left, right = [{h: v for entry in log for h, v in entry.new} for log in (books[0], books[-1])]
        check(len(left) == len(books) and left == right)
        for h, first in left.items():
            second, a, b = [seen(books, h, r) for r in (1, 2, 3)]
            frame = rel.index(second.request)
            i, j = first.page.q, second.page.q
            if product:
                p, q = rel.product_pair(first)
                weights = tuple((1-menu.dot(p, t[q]))/4 for t in rel.FRAMES[frame])
            else:
                weights = relative(rel.retained(first), frame)
            check(weights[j] > 0)
            same += i == j
            copy_excluded += weights[i] == 0
            predicted += weights[i]
            turn = rel.retained(second)
            score -= a.page.w*b.page.w*menu.dot(a.page.q, turn[b.page.q])
    count = 60*len(books)
    radius = sqrt(2*log(640)/count)
    check(abs(same-value(predicted)) <= count*radius/2)
    check(abs(value(score)/count-1/(9 if product else 3)) <= radius)
    return dict(homes=len(books), start=start, count=count, **options, same=same,
                predicted=predicted.coefficients(), score=score.coefficients(),
                copy_excluded=copy_excluded, sha256=sha.hexdigest())


if __name__ == "__main__":
    print(json.dumps([collect(level, product, change) for level in (0, 1)
                      for change in (False, True) for product in (False, True)], indent=2))
