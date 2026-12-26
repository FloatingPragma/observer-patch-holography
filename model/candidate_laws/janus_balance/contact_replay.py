"""Rebuild the contact using oriented permutations and integer interval decisions."""

from random import Random

from ..janus import network
from ..janus_exchange.audit import check
from . import audit, joint_trial, menu


def inspect(level, seed, arm, books, partners, *, samples=0, fixed=False):
    near, dist, end = audit.shells(level)
    check(len(books) == len(near))
    turn, = (r for r in network.frames.turns if r[0] == 0 and r[1] == 7)
    for h, log in enumerate(books):
        mate = partners[h]
        check(mate in near[h] and partners[mate] == h)
        check(len(log) == end+2)
        for t, entry in enumerate(log):
            inbound = tuple((k, books[k][t-1].reply) for k in near[h]) if t else ()
            copies = tuple((k, books[k][0].reply) for k in range(len(books)) if dist[h][k] == t)
            check((entry.tick, entry.received, entry.new) == (t, inbound, copies))
            if t > end:
                check(entry.reply is None)
                continue
            if not t:
                rng = Random(f"Janus reversal/{seed}/{h}")
                rng.randrange(1)
                page, bit, axes = joint_trial.opening(rng.randrange(12), rng.randrange(12), rng)
                key = mate if arm != "split" and mate < h else h
                polarity = 2*Random(f"Janus contact/{seed}/{key}").getrandbits(1)-1
                x = bit*polarity
                check(entry.reply == (mate, (0, 1), (x, page[1], x, 1)))
                low = {0, 1}
                veto = (set(axes) <= low if len(axes) == 1 else
                        len(low.intersection(axes)) == 1 and max(axes) < 8)
                if veto and (h > mate or arm in ("shared", "muted", "split")):
                    bit = -bit
                continue

            prev = log[t-1].reply.page
            p = prev.q if prev.w > 0 else network.opp[prev.q]
            q = 0
            if t == 1:
                s = prev.x*dict(inbound)[mate].page.x
            position = t-samples
            if position <= 0:
                p = network.opp[0] if h > mate and veto else 0
                q = 1
            elif position == 1:
                p = 0 if bit > 0 else network.opp[0]
            elif position <= ((7 if level else 3) if samples else 9):
                receiving = position in ((2, 3, 6, 7) if h < mate else (4, 5, 8, 9))
                if not position % 2:
                    first = turn[turn[1]] if receiving else 1
                    p = first if prev.x > 0 else network.opp[first]
                    q = first if receiving else 0
                elif receiving:
                    q = 1
                    if arm != "muted":
                        reports = books[max(h, mate)][1:1+samples]
                        turns = 1 if fixed else 1+sum(e.reply.page.w for e in reports)
                        signed = s*dict(inbound)[mate].page.w*turns
                        for _ in range(abs(signed)*(1 if position < 6 else 2)):
                            q = turn[q] if signed > 0 else turn.index(q)

            ticket = Random(f"Janus balance/{seed}/{h}/{t}")
            peer = near[h][ticket.randrange(3)]
            u = menu.AXES[audit.sample(menu.sharp(q).masses, ticket)]
            x = network.side(p, u)*(2*(ticket.getrandbits(64) & 1)-1)
            w = network.side(p, u)*network.side(q, u)
            check(entry.reply == (peer, (q, 1), (x, q, x*w, w)))
