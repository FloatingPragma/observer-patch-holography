"""Audit five-home preparations and reconstruct the comparisons from direct copies."""

from functools import cache
from random import Random

from flint import ctx

from ..janus import network
from ..janus_exchange.audit import check
from . import audit, five, four_replay, joint_trial
from .odds_replay import certified


@cache
def tables():
    with ctx.workprec(256):
        return {key: (tuple(row for _, row in entries),
                      tuple(sum(p for p, _ in entries[:i]) for i in range(1, len(entries))))
                for key, entries in five.tables().items()}


def label(seed, h, key):
    labels, thresholds = tables()[key]
    return labels[certified(Random(f"Janus five/{seed}/{h}/{key}"), thresholds)]


def rotated(p, x, y):
    # Native slot permutations from half turns, independent of the reset routine.
    if x < 0:
        p = (3, 2, 1, 0, 5, 4, 7, 6, 10, 11, 8, 9)[p]
    if y < 0:
        p = (1, 0, 3, 2, 6, 7, 4, 5, 11, 10, 9, 8)[p]
    return p


def inspect(seed, setting, cut, books):
    near, distances, end = audit.shells(1)
    replays = {}

    def page(h, t):
        return books[h][t].reply.page

    def post(h, t, value):
        replays[h, t] = four_replay.reply(seed, h, t, near[h], network.pole(0, value))

    def pair(h, j, t):
        mask = 2*Random(f"Janus five opening/{seed}/{t}/{min(h, j)}").getrandbits(1)-1
        for home, peer in ((h, j), (j, h)):
            rng = Random(f"Janus reversal/{seed+100000*t}/{home}")
            rng.randrange(1)
            raw, bit, _ = joint_trial.opening(rng.randrange(12), rng.randrange(12), rng)
            replays[home, t] = peer, (0, 1), (mask*bit, raw[1], mask*bit, 1)
        return page(h, t).x*mask, page(j, t).x*mask

    used = set()
    for row in five.paths():
        a, b, c, d, e = row
        check(distances[a][e] == 4 and all(v in near[u] for u, v in zip(row, row[1:])))
        check(used.isdisjoint(row))
        used.update(row)
        flags = label(seed, c, "flags")
        inner = []
        ports = {}
        for step, flank, tip in ((1, b, a), (2, d, e)):
            endpoint, first = pair(tip, flank, 0)
            second, bit = pair(flank, c, step)
            inner.append(bit)
            _, pad = pair(flank, c, step+2)
            tag = (flags//2 if step == 1 else flags % 2)
            post(c, step+4, (1-2*tag)*pad)
            use = int(page(c, step+4).w < 0) if cut else tag
            ports[flank] = rotated(label(seed, flank, f"side{use}"), first, second)
            post(tip, 7, endpoint)
            post(flank, 8, page(flank, 0).x*page(tip, 0).x*page(tip, 7).w)
        ports[c] = rotated(label(seed, c, f"centre{flags}"), *inner)
        for h, role in zip(row[1:4], setting, strict=True):
            tag = dict(X=2, Y=4, Z=11)[role]
            replays[h, 7] = four_replay.reply(seed, h, 7, near[h], ports[h], tag, (role, 0, 1))

        # Build signed Pauli products directly from the five original probes.
        i, j, k, l, m = (page(h, 7).w for h in row)
        x, y, z, w = (page(u, t).x*page(v, t).x
                      for u, v, t in zip(row, row[1:], (0, 1, 2, 0)))
        results = {
            "XXX": (x*i*j, w*l*m, x*w*i*j*l*m),
            "YXX": (y*j*k, y*w*j*k*l*m),
            "XYY": (z*k*l, x*z*i*j*k*l),
            "ZZY": (x*y*z*i*j*k*l,),
            "YZZ": (-y*z*w*j*k*l*m,),
        }
        for tick, sign in enumerate(results[setting], 9):
            post(c, tick, sign)
    four_replay.verify(books, near, distances, end, replays, post)
