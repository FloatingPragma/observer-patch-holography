"""An ordinary pair of fixed reports chooses between waiting and turning."""

from functools import cache
from random import Random

from ...janus import law as janus, network
from ...janus_exchange.law import settle_pages
from .. import return_rule, sign_channel
from ..exact import Q
from . import echo, law

RATE = 1-law.D/(2*(1-law.C))


def active(a, b):
    return a.x == b.x or (a if a.x > 0 else b).w > 0


@cache
def advance(v, hand, reverse):
    u = echo.frame(hand, 2 if reverse else 0)
    local = echo.rechart(v, tuple(u.index(k) for k in network.ports))
    average = law.transport(local, not reverse)
    step = law.mix(Q(1)/RATE, average, 1-Q(1)/RATE, local)
    return echo.rechart(step, u)


@cache
def probe(v, q):
    return sign_channel.compile_reply((1+law.inner(v, law.direction(q)))/2, limit=15)


def challenge(level, h, j, v, rng):
    send = network.transmit
    request = rng.choice(return_rule.PORTS)
    q, flag = send(level, j, h, (request, 1))
    x = 2*rng.getrandbits(1)-1
    w = sign_channel.draw(probe(v, q), rng)
    i, a = send(level, h, j, (q, x))
    k, b = send(level, h, j, (q, x*w))
    confirm, c = send(level, j, h, (q, janus.compare(a, b)))
    if (i, k, confirm, q) != (request,)*4 or (flag, a, b, c) != (1, x, x*w, w):
        raise ValueError("Broken sharp contact")
    return janus.Page(a, q, b, c)


def settle(level, seed, order=0):
    near = network.levels()[level][0].across.tolist()
    back = [{j: near[j].index(h) for j in row} for h, row in enumerate(near)]
    memory = {}
    stop = 4*(level+1)

    def write(h, r, old, heard, neighbours):
        pages = []
        for slot, j in enumerate(neighbours):
            rng = Random(f"Janus wait/{level}/{seed}/{h}/{j}/{r}")
            if r <= stop:
                if not r:
                    memory[h, j] = law.direction(1), False
                elif active(old[slot], heard[j][back[h][j]]):
                    v, reverse = memory[h, j]
                    memory[h, j] = advance(v, int(h > j), reverse), not reverse
            if r == stop:
                pages.append(challenge(level, h, j, memory[h, j][0], rng))
            else:
                p, q = 0, 1
                if r > stop:
                    q = old[slot].q
                    p = network.pole(q, old[slot].w)
                pole, _ = janus.exact_pole(q, iter(lambda: rng.getrandbits(64), None))
                pages.append(janus.service(level, h, j, p, q, pole))
        return tuple(pages)

    def relay(chart, j, h, word):
        return tuple(janus.relay(chart, j, h, page) for page in word)

    return settle_pages(level, order, write, relay)
