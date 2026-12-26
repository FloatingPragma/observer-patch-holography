"""Turn the second sharp question in either order on a delivered sign."""

from random import Random

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import clock, joint, law, menu


def settle(level, seed, order, *, probe, follow=None, other=False, tagged=None):
    if tagged not in (None, "private", "recorded", "reused", "public"):
        raise ValueError("Unknown reset")
    if tagged is not None and (probe or other or follow is not None):
        raise ValueError("The tag test uses only the ordinary calibration")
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
            if tagged == "reused":
                tag, bit = joint.comparison(
                    lambda u: network.side(p, u), lambda v: network.side(q, v), rng
                )
                pending[h] = bit
                mask = bit*(1 if rng.getrandbits(1) else -1)
                return joint.post(level, h, peer, (0, 1), tag, mask)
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
            if tagged == "private":
                k = Random(f"Janus private axis/{seed}/{h}").choice((4, 5))
            elif tagged == "reused":
                k = 4 if pending.pop(h) > 0 else 5
            elif tagged == "public":
                k = 4 if old.page.x > 0 else 5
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
                q, sign = pending.pop(h)
                if other:
                    return ask(q, (5 if q in (4, network.opp[4]) else 4, 1))
                rng = Random(f"Janus second axis/{seed}/{h}")
                j = rng.choice((4, 5))
                if tagged is not None and sign < 0:
                    rows = clock.change(menu.sharp(j).outlets, (0, 1))
                    return ask(q, law.JOINT, clock.register(rows))
                return ask(q, (j, 1))
        if follow is not None and t in (4, 5):
            return ask(*follow(h, t, selected[h], old.page))
        return ask(previous)

    return settle_pages(level, order, write, law.relay)
