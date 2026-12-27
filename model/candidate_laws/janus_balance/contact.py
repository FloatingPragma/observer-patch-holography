"""An opening orientation shared across a contact. Only recorded signs guide the probes."""

from random import Random

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import law, odds, pair


ARMS = ("split", "shared", "single", "muted")
RING = network.frames.R[0]


def settle(level, seed, order, arm, *, samples=0, fixed=False):
    if arm not in ARMS or level not in (0, 1):
        raise ValueError("Unknown contact preparation")
    if samples or fixed:
        if arm != "single" or samples not in ((1, 2, 4) if level else (1, 2)):
            raise ValueError("Unsupported ring preparation")
    links = odds.partners(level)
    reset = {}
    parity = {}
    source = {}
    dial = {}

    def write(h, t, old, heard, neighbours):
        j = links[h]
        if not t:
            key = h if arm == "split" else min(h, j)
            rng = Random(f"Janus contact/{seed}/{key}")
            mask = 1 if rng.getrandbits(1) else -1
            reply, (a, b) = pair.opening(level, seed, h, (j,), False, orientation=mask)
            sign = 1 if a == 4 else -1
            if samples:
                # The sender retains a comparison, never the incoming addresses.
                source[h] = network.opp[0] if h > j and b != 1 else 0
                dial[h] = 1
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
        if 1 < t <= samples+1 and not fixed:
            answer = last.w if h > j else heard[j].page.w
            dial[h] = (dial[h]+answer) % len(RING)
        if t <= samples:
            return ask(source[h], 1)
        if t == samples+1:
            return ask(reset.pop(h), 0)

        p = network.pole(last.q, last.w)
        offset = t-samples-2
        visits = (3 if level else 1) if samples else 4
        if offset < 2*visits:
            visit = offset//2
            receiver = (h < j) == (visit % 2 == 0)
            if offset % 2 == 0:
                if receiver:
                    return ask(network.pole(RING[2], last.x), RING[2])
                return ask(network.pole(1, last.x), 0)
            if receiver:
                count = 0 if arm == "muted" else 1+visit//2
                steps = count*dial.get(h, 1)
                return ask(p, RING[(steps*parity[h]*heard[j].page.w) % len(RING)])
        return ask(p, 0)

    return settle_pages(level, order, write, law.relay)
