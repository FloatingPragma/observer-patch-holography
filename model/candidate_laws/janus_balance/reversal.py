"""Turn the second sharp question in either order on a delivered sign."""

from random import Random

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import clock, joint, law


def settle(level, seed, order, *, probe, follow=None, other=False):
    if probe and (follow is not None or other):
        raise ValueError("Only the calibration has two ordinary resets")
    selected = {}
    # The pending second direction and the received mask belong only to h.
    pending = {}

    def write(h, t, old, heard, neighbours):
        if not t:
            rng = Random(f"Janus reversal/{seed}/{h}")
            peer = rng.choice(neighbours)
            p, q = rng.randrange(12), rng.randrange(12)
            return joint.joint_reply(level, h, peer, p, q, rng, (0, 1))

        def ask(p, request=None, table=None):
            slot, selected, draw = law.ticket(seed, h, t, request, table)
            return law.service(level, h, neighbours[slot], p, selected, draw, table)

        if t == 1:
            turn = joint.TURNS[old.page.q]
            rng = Random(f"Janus test axis/{seed}/{h}")
            k = rng.choice((0, 1) if probe else (4, 5))
            reply = ask(rng.randrange(12), (turn[k], 1))
            if follow is not None:
                selected[h] = -reply.page.w
            sign = heard[neighbours[0]].page.x
            pending[h] = network.pole(k, -reply.page.w), sign
            return reply

        previous = network.pole(old.page.q, old.page.w)
        if probe and t == 2:
            q, sign = pending.pop(h)
            return ask(q, law.JOINT, clock.register(clock.at(0, sign)))
        if not probe:
            if t == 2:
                return ask(previous, (4, 1))
            if t == 3:
                q, _ = pending.pop(h)
                if other:
                    return ask(q, (5 if q in (4, network.opp[4]) else 4, 1))
                rng = Random(f"Janus second axis/{seed}/{h}")
                return ask(q, (rng.choice((4, 5)), 1))
        if follow is not None and t in (4, 5):
            return ask(*follow(h, t, selected[h], old.page))
        return ask(previous)

    return settle_pages(level, order, write, law.relay)
