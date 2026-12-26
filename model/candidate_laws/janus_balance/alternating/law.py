"""Two alternating signed histories at each matched contact. No joint table."""

from functools import cache
from random import Random
from typing import NamedTuple

from ...janus import law as janus, network
from ...janus_exchange.law import settle_pages
from .. import law, odds, sign_channel
from ..exact import Q
from ..menu import dot


def inner(v, w):
    return sum(a*b for a, b in zip(v, w, strict=True))/2


@cache
def direction(p):
    return tuple(dot(p, j) for j in (0, 1, 7, 10, 11, 5))


def mix(a, v, b, w):
    return tuple(a*x+b*y for x, y in zip(v, w, strict=True))


# Adjacent input and two opposite senses about it. No fitted weights.
G = dot(0, 1)
PLUS, MINUS = (1+G)/2, (1-G)/2
M = mix(PLUS, direction(5), MINUS, direction(7))
W = mix(PLUS, direction(5), -MINUS, direction(7))
D = inner(M, M)
E = mix(1, direction(0), -G/D, M)
F = mix(1, W, -G/D, M)
N = inner(E, E)
C = inner(E, F)/N


def transport(v, forward):
    """Continue the oriented transverse comparison, reversing it on return."""
    base = mix(C, v, (1-C)*inner(M, v)/D, M)
    turn = mix(inner(E, v)/N, F, -inner(F, v)/N, E)
    return mix(1, base, 1 if forward else -1, turn)


def step(v, sign, forward):
    scale = 1+sign*inner(M, v)
    return mix(Q(1)/scale, transport(v, forward), Q(sign)/scale, M)


@cache
def responses(anchor, starts_forward, count):
    """Opposite products cancel. Only the excess comparisons need evaluation."""
    v = direction(anchor)
    forward = starts_forward
    for _ in range(abs(count)):
        v = step(v, 1 if count > 0 else -1, forward)
        forward = not forward
    return v


class Record(NamedTuple):
    anchor: int
    starts_forward: bool
    count: int = 0
    sharp: bool = False


def advance(record, reply):
    p = reply.page
    if record.sharp:
        forward = record.starts_forward ^ bool(record.count % 2)
        return Record(network.pole(p.q, p.w), not forward)
    return Record(record.anchor, record.starts_forward, record.count+p.w, p.x > 0)


@cache
def decision(record, request, turned=False):
    v = responses(record.anchor, record.starts_forward, record.count)
    if turned:
        if not record.sharp:
            raise ValueError("Only a terminal sharp comparison can turn")
        v = mix(2*inner(v, M)/D, M, -1, v)
    y = inner(v, direction(request[0]) if record.sharp else M)
    limit = 19 if turned else (13 if record.sharp else 2)
    return sign_channel.compile_reply((1+y)/2, limit=limit)


def exchange(level, seed, h, r, peer, record, *, pulse=None, turned=False):
    send = network.transmit
    rng = Random(f"Janus alternating/{level}/{seed}/{h}/{r}")
    request = (rng.randrange(12), 1) if record.sharp else law.JOINT
    code = send(level, peer, h, request)
    x = 2*rng.getrandbits(1)-1 if pulse is None else pulse
    w = sign_channel.draw(decision(record, code, turned), rng)
    q = code[0]
    i, a = send(level, h, peer, (q, x))
    j, b = send(level, h, peer, (q, x*w))
    k, c = send(level, peer, h, (q, janus.compare(a, b)))
    if code != request or (i, j, k) != (q, q, q) or (a, b, c) != (x, x*w, w):
        raise ValueError("Broken alternating contact")
    return law.Reply(peer, code, janus.Page(a, q, b, c))


def settle(level, seed, order=0):
    peer = odds.partners(level)
    memory = {}

    def write(h, r, old, heard, neighbours):
        j = peer[h]
        if old is None:
            current, waiting = Record(1, h < j), Record(1, j < h)
        else:
            sent, waiting = memory[h]
            current, waiting = advance(waiting, heard[j]), advance(sent, old)
        memory[h] = current, waiting
        return exchange(level, seed, h, r, j, current)

    return settle_pages(level, order, write, law.relay)
