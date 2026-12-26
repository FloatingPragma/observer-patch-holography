"""Store the relative turn selected by the comparison. All four questions are local."""

from functools import cache
from random import Random

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import joint, law, menu
from .exact import Q, choose


def frames():
    result = []
    remaining = set(network.frames.turns)
    while remaining:
        v = min(remaining)
        row = tuple(tuple(v[k] for k in r) for r in joint.TURNS)
        result.append(row)
        remaining.difference_update(row)
    return tuple(result)


FRAMES = frames()


def code(frame):
    return frame % 12, 1 if frame < 12 else -1


def index(request):
    v, sign = request
    n = v if sign == 1 else v+12
    if not 0 <= n < len(FRAMES) or request != code(n):
        raise ValueError("Invalid frame")
    return n


def retained(reply):
    return FRAMES[index(reply.request)][reply.page.q]


def product_pair(reply):
    p = reply.page.q
    return p, network.opp[retained(reply).index(p)]


@cache
def calibration(p, q):
    """Probability of the first label on the unturned product instrument."""
    return (1-menu.dot(p, q))/4


@cache
def distribution(turn, frame):
    # The sampled opposite pairs have one third of the relation contrast.
    weights = []
    for option in FRAMES[frame]:
        mixture = sum(calibration(network.opp[turn[k]], option[k]) for k in network.ports)/12
        weights.append(3*mixture-Q(1)/2)
    if min(weights) < 0 or sum(weights) != 1:
        raise ValueError("No compatible answer")
    return tuple(weights)


def opening(seed, home):
    rng = Random(f"Janus relative pair/{seed}/{home}")
    return rng.randrange(15), rng.randrange(12), rng.randrange(12)


def settle(level, seed, order, *, product=False, change=False):
    relations = {}

    def write(h, r, old, heard, neighbours):
        if r < 2:
            rng = Random(f"Janus paired signs/{seed}/{h}/{r}")
            peer = rng.choice(neighbours)
            if r == 0:
                frame, p, q = opening(seed, h)
            else:
                frame = index(old.request)
                if change:
                    frame = (frame+1+heard[neighbours[0]].page.q) % len(FRAMES)
                if not product:
                    weights = distribution(retained(old), frame)
                    tag = choose(weights, iter(lambda: rng.getrandbits(64), None))
                    mask = 1 if rng.getrandbits(1) else -1
                    return joint.post(level, h, peer, code(frame), tag, mask)
                p, q = product_pair(old)
            local = FRAMES[frame][0].index(p)
            return joint.joint_reply(level, h, peer, local, q, rng, code(frame))

        if r == 2:
            # Choose both product directions before sampling either sharp question.
            if product:
                p, relations[h] = product_pair(old)
            else:
                relations[h] = retained(old)
                p = Random(f"Janus fair end/{seed}/{h}").randrange(12)
        elif r == 3:
            stored = relations.pop(h)
            if product:
                p = stored
            else:
                # The second port is the opposite of the signed first request in its frame.
                signed = network.pole(old.page.q, old.page.w)
                p = network.opp[stored.index(signed)]
        else:
            p = network.pole(old.page.q, old.page.w)
        slot, request, draw = law.ticket(seed, h, r, None)
        return law.service(level, h, neighbours[slot], p, request, draw)

    return settle_pages(level, order, write, law.relay)
