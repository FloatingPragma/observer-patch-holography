"""Resolve one comparison before or after a neighbour asks which sign to keep."""

from functools import cache
from random import Random

from ...janus import law as janus, network
from ...janus_exchange.law import settle_pages
from .. import sign_channel
from ..exact import Q
from . import law, waiting

WEAK, CLOCK = Q(3)/5, Q(4)/5
BIAS = 2*waiting.RATE-1


@cache
def coin(mean):
    return sign_channel.compile_reply((1+mean)/2, limit=24)


@cache
def continuation(port, weak, clock):
    """Signed weights (0 if unused) for the two readings on one response."""
    return update(law.direction(port), weak, clock, True)


def update(v, weak, clock, forward):
    a = 1+weak*law.inner(law.M, v)+clock*BIAS
    moved = law.transport(v, forward)
    base = law.mix(1+clock, moved, -2*clock*(1-waiting.RATE), v)
    inverse = Q(1)/a
    return law.mix(inverse, base, inverse*weak, law.M)


def pulses(level, h, j, q, first, second):
    send = network.transmit
    request = send(level, j, h, (q, 1))
    i, x = send(level, h, j, (request[0], first))
    k, y = send(level, h, j, (request[0], second))
    confirm, w = send(level, j, h, (q, janus.compare(x, y)))
    if request != (q, 1) or (i, k, confirm, x, y, w) != (q, q, q, first, second, first*second):
        raise ValueError("Broken comparison")
    return janus.Page(x, q, y, w)


@cache
def opening_mean(port):
    return law.inner(law.M, law.direction(port))


@cache
def terminal(port, weak, clock, q):
    v = continuation(port, weak, clock)
    return coin(law.inner(v, law.direction(q)))


@cache
def reverse_question(port, weak, clock, y):
    v = continuation(port, weak, clock)
    return coin(WEAK*law.inner(law.M, v)-y*CLOCK*BIAS)


@cache
def reverse_return(port, weak, clock, y, label):
    v = continuation(port, weak, clock)
    end = update(v, label*WEAK, -y*label*CLOCK, False)
    return coin(law.inner(end, law.direction(port)))


def settle(level, seed, order=0, *, flip=None, reverse=False, flip_reverse=None):
    """Intervene on one choice (author, partner) at its own decision point."""
    if flip_reverse is not None and not reverse:
        raise ValueError("No second comparison")
    near = network.levels()[level][0].across.tolist()
    back = [{j: near[j].index(h) for j in row} for h, row in enumerate(near)]
    openings, pending, retained = {}, {}, {}

    def page(h, j, r, prior, incoming):
        rng = Random(f"Janus fork/{level}/{seed}/{h}/{j}/{r}")

        def ordinary(p, q, reverse=False):
            u, _ = janus.exact_pole(q, iter(lambda: rng.getrandbits(64), None))
            return janus.service(level, h, j, p, q, network.opp[u] if reverse else u)

        def product(q, w):
            mask = 2*rng.getrandbits(1)-1
            return pulses(level, h, j, q, mask, w*mask)

        if r == 0:
            return ordinary(4, 4)
        if r == 1:
            port = openings[h, j] = network.pole(prior.q, prior.w)
            if not rng.getrandbits(1):
                return ordinary(0, 0)
            c = sign_channel.draw(coin(CLOCK*BIAS), rng)
            s = sign_channel.draw(coin(WEAK*opening_mean(port)/(1+c*CLOCK*BIAS)), rng)
            retained[h, j] = s*WEAK, c*CLOCK
            return pulses(level, h, j, 1, s, c)
        if r == 2:
            if incoming.q not in (0, 1):
                raise ValueError("Missing partner arm")
            pending[h, j] = prior
            return ordinary(0, 0, flip == (j, h))
        port = openings[h, j]
        if r == 3:
            weak = incoming.x > 0
            record = pending.pop((h, j))
            if record.q == 1:
                label = record.x if weak else record.y
            else:
                label = sign_channel.draw(coin(opening_mean(port) if weak else BIAS), rng)
                retained[h, j] = (Q(label), Q()) if weak else (Q(), Q(label))
            return product(0, label)
        if reverse and r == 4:
            y = 2*rng.getrandbits(1)-1
            if flip_reverse == (h, j):
                y = -y
            rule = reverse_question(port, *retained[h, j], y)
            label = sign_channel.draw(rule, rng)
            retained[h, j] = reverse_return(port, *retained[h, j], y, label)
            return product(int(y > 0), label)
        if reverse and r == 5:
            rule = retained.pop((h, j))
            return product(port, sign_channel.draw(rule, rng))
        if r == 4:
            q = rng.choice((1, 11))
            rule = terminal(port, *retained.pop((h, j)), q)
            return product(q, sign_channel.draw(rule, rng))
        return ordinary(network.pole(prior.q, prior.w), prior.q)

    def write(h, r, old, heard, neighbours):
        return tuple(page(h, j, r, old[k] if r else None,
                          heard[j][back[h][j]] if r else None)
                     for k, j in enumerate(neighbours))

    def relay(chart, j, h, word):
        return tuple(janus.relay(chart, j, h, page) for page in word)

    return settle_pages(level, order, write, relay)
