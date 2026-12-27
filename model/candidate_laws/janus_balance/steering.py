"""An axial reading precedes a conditional sharp setting, in both directions."""

from random import Random

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import law, odds, pair


def settle(seed, order, control):
    partner = odds.partners(1)
    reset = {}
    parity = {}

    def write(h, t, old, heard, neighbours):
        j = partner[h]
        if t == 0:
            source = Random(f"Janus contact/{seed}/{min(h, j)}")
            orientation = 2*source.getrandbits(1)-1
            reply, (a, b) = pair.opening(1, seed, h, (j,), False, orientation=orientation)
            sign = 1 if a == 4 else -1
            if h > j and b != 1:
                sign = -sign
            reset[h] = network.pole(0, sign)
            return reply

        def ask(p, q):
            k, request, draw = law.ticket(seed, h, t, (q, 1))
            return law.service(1, h, neighbours[k], p, request, draw)

        if t == 1:
            parity[h] = old.page.x*heard[j].page.x
            return ask(reset.pop(h), 0)

        step = (t-2) % 5
        if not step:
            return ask(1, 0)
        first = (step <= 2) == (h < j)
        if first:
            return ask(1, int(step % 2 == 0))
        if step % 2:
            return ask(1, 1)
        advance = 0 if control else heard[j].page.w
        return ask(1, network.frames.R[0][(advance-1)*parity[h] % 5])

    return settle_pages(1, order, write, law.relay)
