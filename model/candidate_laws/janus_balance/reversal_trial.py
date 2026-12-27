"""Reproduce the book and score only delivered replies, conditioning on a public sign."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, clock, joint, joint_trial, law, menu, relation_trial, reversal


def inspect(level, seed, books, probe, follow=None, other=False, tagged=None, pair=None):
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
            if t == 0:
                rng = Random(f"Janus reversal/{seed}/{h}")
                peer = near[h][rng.randrange(3)]
                p, q = rng.randrange(12), rng.randrange(12)
                page, bit, axes = joint_trial.opening(p, q, rng)
                check(entry.reply == (peer, (0, 1), page))
                continue

            rng = Random(f"Janus balance/{seed}/{h}/{t}")
            peer = near[h][rng.randrange(3)]
            prev = log[t-1].reply.page
            p = network.pole(prev.q, prev.w)
            table = None
            if t == 1:
                source = Random(f"Janus test axis/{seed}/{h}")
                k = source.randrange(2)+(0 if probe else 4)
                p = source.randrange(12)
                request = joint.TURNS[prev.q][k], 1
            elif pair is not None and t in (2, 3):
                p, request, table = pair(log, t, bit, axes)
            elif t == 2 and not probe:
                request = 4, 1
            elif t == (2 if probe else 3):
                first = log[1].reply.page
                turn = joint.TURNS[log[0].reply.page.q]
                p = turn.index(network.pole(first.q, -first.w))
                if probe:
                    request = 0, -1
                elif other:
                    request = 9-turn.index(first.q), 1
                else:
                    j = 4+Random(f"Janus second axis/{seed}/{h}").randrange(2)
                    request = j, 1
                    if tagged == "private":
                        reset = Random(f"Janus private axis/{seed}/{h}").randrange(2)
                        p = network.pole(4+reset, -first.w)
                    elif tagged in ("reused", "public"):
                        raw = bit if tagged == "reused" else log[0].reply.page.x
                        p = network.pole(4+int(raw < 0), -first.w)
                    if tagged is not None and log[1].received[0][1].page.x < 0:
                        request = law.JOINT
                        table = law.certified(clock.change(menu.sharp(j).outlets, (0, 1)))
            elif follow is not None and t in (4, 5):
                p, request, table = follow(h, t, log)
            else:
                request = rng.randrange(12), 1
            if table is None and request == (0, -1):
                sign = books[near[h][0]][0].reply.page.x
                word = (0, 1) if sign > 0 else (1, 0)
                table = clock.register(clock.change(menu.sharp(0).outlets, word))
            elif table is None:
                table = menu.sharp(request[0])
            axis = audit.sample(table.masses, rng)
            orient = 1 if rng.getrandbits(64) & 1 else -1
            i = audit.sample(table.plus[axis], rng)
            j = audit.sample(table.minus[axis], rng)
            side = network.side(p, menu.AXES[axis])
            q, w = table.outlets[i if side > 0 else j].tag
            x = orient*side
            check(entry.reply == (peer, request, (x, q, x*w, w)))


def read(books, probe):
    """The first shared reports and the direct peers' subsequent copies."""
    left, right = [{h: v for entry in log for h, v in entry.new} for log in (books[0], books[-1])]
    check(len(left) == len(books) and left == right)
    for h, opening in left.items():
        first = relation_trial.seen(books, h, 1)
        second = relation_trial.seen(books, h, 2)
        d = -first.page.w
        if probe:
            origin, source = books[h][1].received[0]
            check(source == left[origin])
            k = joint.TURNS[opening.page.q].index(first.page.q)
            yield 2*k+int(source.page.x < 0), d*second.page.w
        else:
            x = second.page.w
            y = relation_trial.seen(books, h, 3).page.w
            yield from enumerate((x, y, d*y, d*x*y))


def collect(level, probe):
    start = 18100000+level*1000+10000*probe
    sha = sha256()
    counts = Counter()
    for seed in range(start, start+120):
        books = reversal.settle(level, seed, seed % 3, probe=probe)
        if seed == start:
            for order in range(3):
                check(books == reversal.settle(level, seed, order, probe=probe))
        inspect(level, seed, books, probe)
        counts.update(read(books, probe))
        sha.update(bytes.fromhex(digest(books)))
    return dict(homes=len(books), start=start, probe=probe, sha256=sha.hexdigest(),
                signs=[[counts[i, a] for a in (-1, 1)] for i in range(4)])


if __name__ == "__main__":
    print(json.dumps([collect(level, probe) for probe in (False, True)
                      for level in (0, 1)], indent=2))
