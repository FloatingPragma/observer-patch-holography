"""An opening orientation shared across a contact. Only recorded signs guide the probes."""

from random import Random

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import law, odds, pair


ARMS = ("split", "shared", "single", "muted")
RING = network.frames.R[0]


def settle(level, seed, order, arm):
    if arm not in ARMS or level not in (0, 1):
        raise ValueError("Unknown contact preparation")
    links = odds.partners(level)
    reset = {}
    parity = {}

    def write(h, t, old, heard, neighbours):
        j = links[h]
        if not t:
            key = h if arm == "split" else min(h, j)
            rng = Random(f"Janus contact/{seed}/{key}")
            mask = 1 if rng.getrandbits(1) else -1
            reply, (a, b) = pair.opening(level, seed, h, (j,), False, orientation=mask)
            sign = 1 if a == 4 else -1
            if b != 1 and (arm != "single" or h > j):
                sign = -sign
            reset[h] = network.pole(0, sign)
            return reply

        def ask(p, q):
            slot, selected, draw = law.ticket(seed, h, t, (q, 1))
            return law.service(level, h, neighbours[slot], p, selected, draw)

        last = old.page
        if t == 1:
            parity[h] = last.x*heard[j].page.x
            return ask(reset.pop(h), 0)

        p = network.pole(last.q, last.w)
        if t < 10:
            visit = (t-2)//2
            receiver = (h < j) == (visit % 2 == 0)
            if t % 2 == 0:
                if receiver:
                    return ask(network.pole(RING[2], last.x), RING[2])
                return ask(network.pole(1, last.x), 0)
            if receiver:
                count = 0 if arm == "muted" else 1+visit//2
                return ask(p, RING[(count*parity[h]*heard[j].page.w) % 5])
        return ask(p, 0)

    return settle_pages(level, order, write, law.relay)
