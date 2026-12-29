"""A three-comparison instrument for two private opening directions at one home."""

from functools import cache
from itertools import combinations
from random import Random

from ..janus import law as janus, network
from ..janus_exchange.law import settle_pages
from . import law, menu
from .exact import Q, ROOT, choose


def frames():
    """Find the four-turn frames using only native permutations."""
    def compose(a, b):
        return tuple(a[j] for j in b)

    unit = network.ports
    half = [a for a in network.frames.turns if a != unit and compose(a, a) == unit]
    return sorted({tuple(sorted((unit, a, b, compose(a, b))))
                   for a, b in combinations(half, 2) if compose(a, b) == compose(b, a)})


TURNS = frames()[0]
PAIRS = tuple(combinations(menu.AXES, 2))
DOUBLE = (3*ROOT-5)/2


@cache
def candidates(u, v):
    """Given two oriented answers, return the common choices inside their cell."""
    cell = [k for k in network.ports if network.side(k, u) == network.side(k, v) == 1]
    return tuple(i for i in cell if all(network.side(k, i) == 1 for k in cell))


def aim(ask, rng):
    n = choose((1-DOUBLE, DOUBLE), iter(lambda: rng.getrandbits(64), None))
    if n == 0:
        u = rng.choice(menu.AXES)
        return network.pole(u, ask(u))
    u, v = rng.choice(PAIRS)
    return rng.choice(candidates(network.pole(u, ask(u)), network.pole(v, ask(v))))


def comparison(first, second, rng):
    """Each callback returns one sign. Neither port address is exposed."""
    w = aim(second, rng)
    oriented = tuple(r[w] for r in TURNS)
    j = rng.randrange(4)
    y = first(oriented[j])
    # Post the turn pointing away from the first input in this opposite pair.
    tag = j if y < 0 else oriented.index(network.opp[oriented[j]])
    return tag, y


def detector(first, second, rng):
    tag, y = comparison(first, second, rng)
    return tag, y*(1 if rng.getrandbits(1) else -1)


def joint_reply(level, h, peer, p, q, rng, request=law.JOINT):
    tag, mask = detector(lambda u: network.side(p, u), lambda v: network.side(q, v), rng)
    return post(level, h, peer, request, tag, mask)


def post(level, h, peer, request, tag, mask):
    send = network.transmit
    if send(level, peer, h, request) != request:
        raise ValueError("Request changed")
    i, a = send(level, h, peer, (tag, mask))
    j, b = send(level, h, peer, (tag, mask))
    k, answer = send(level, peer, h, (i, janus.compare(a, b)))
    if not (i == j == k == tag and a == b == mask and answer == 1):
        raise ValueError("Broken reply")
    return law.Reply(peer, request, janus.Page(a, i, b, answer))


def reset(tag):
    """Among native product preparations choose one maximizing repeat probability."""
    return network.opp[TURNS[tag][tag]]


@cache
def programmed(q):
    """Independent control. This menu knows the full second input."""
    return menu.compile_menu(tuple(
        menu.sharp_outlet(network.opp[turn[q]], Q(1)/2, (i, 1))
        for i, turn in enumerate(TURNS)
    ))


def question(r, second, old):
    if r == 0:
        return law.JOINT, programmed(second)
    if r == 1:
        return law.JOINT, programmed(reset(old.page.q))
    return None, None


def settle(level, seed, pairs, order, *, control=False):
    if len(pairs) != network.levels()[level][0].n_homes:
        raise ValueError("Need one pair per home")
    if any(v not in network.ports for pair in pairs for v in pair):
        raise ValueError("Unknown port")
    if control:
        start = [p for p, _ in pairs]

        def protocol(h, r, old, heard):
            return question(r, pairs[h][1], old)

        return law.run(level, seed, start, protocol, order)

    def write(h, r, old, heard, neighbours):
        if r < 2:
            p, q = pairs[h] if not r else (old.page.q, reset(old.page.q))
            rng = Random(f"Janus paired signs/{seed}/{h}/{r}")
            return joint_reply(level, h, rng.choice(neighbours), p, q, rng)
        p = network.pole(old.page.q, old.page.w)
        slot, request, draw = law.ticket(seed, h, r, None)
        return law.service(level, h, neighbours[slot], p, request, draw)

    return settle_pages(level, order, write, law.relay)
