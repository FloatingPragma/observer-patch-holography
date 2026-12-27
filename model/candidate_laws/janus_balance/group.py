"""Two grouped questions at one home. Pulse addresses carry the question and reply."""

from functools import cache
from random import Random

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import joint, law, relation
from .exact import Q, ROOT, choose

F, G = 0, 3
P, CROSS = (0, 1), (0, 2)
FINE_F, FINE_G = (F, 1), (G, 1)
GROUP_F, GROUP_G = (F, -1), (G, -1)


def unit(i):
    return tuple(Q(int(i == k)) for k in range(4))


def mixer():
    # Calibrate magnitudes on the earlier detector. The three overlaps in each
    # row leave just two summands in each distinct row product.
    a, b, d = (ROOT-1)/4, (ROOT+1)/4, Q(1)/2
    z = Q()
    rows = ((a, b, d, z), (b, -a, z, d), (d, z, -a, -b), (z, d, -b, a))
    for row, t in zip(rows, relation.FRAMES[G], strict=True):
        if tuple(x*x for x in row) != relation.distribution(t, F):
            raise ValueError("Calibration changed")
    return rows


MIX = mixer()


def inner(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


@cache
def alternatives(memory, request, shift, hidden):
    frame, row = memory
    target, mode = request
    if target != frame:
        # The chosen signs make the reverse equal to the forward switch.
        row = tuple(inner(v, row) for v in MIX)
    if mode == 1 or hidden:
        groups = [(i,) for i in range(4)]
    else:
        selected = P if target == F else CROSS
        groups = [tuple(i for i in range(4) if ((i ^ shift) in selected) == answer)
                  for answer in (False, True)]
    total = inner(row, row)
    replies = []
    for group in groups:
        kept = tuple(x if i in group else Q() for i, x in enumerate(row))
        replies.append((inner(kept, kept)/total, kept))
    return tuple(replies)


def advance(memory, request, shift, hidden, rng):
    replies = alternatives(memory, request, shift, hidden)
    tag = choose(tuple(w for w, _ in replies), iter(lambda: rng.getrandbits(64), None))
    frame, mode = request
    if mode == 1:
        return tag, None
    if hidden:
        return int((tag ^ shift) in (P if frame == F else CROSS)), (frame, unit(tag))
    return tag, (frame, replies[tag][1])


def settle(level, seed, order, *, hidden=False):
    live = {}

    def write(h, r, old, heard, neighbours):
        if r == 0:
            rng = Random(f"Janus group/{seed}/{h}/{r}")
            peer = rng.choice(neighbours)
            p, q = rng.randrange(12), rng.randrange(12)
            answer = joint.joint_reply(level, h, peer, p, q, rng, FINE_F)
            i = answer.page.q
            live[h] = (i ^ 1, (F, unit(i)))
            return answer
        if h in live:
            rng = Random(f"Janus group/{seed}/{h}/{r}")
            peer = rng.choice(neighbours)
            shift, memory = live.pop(h)
            if r == 3:
                request = rng.choice((FINE_F, FINE_G, GROUP_G))
            else:
                request = {1: GROUP_G, 2: GROUP_F, 4: GROUP_F, 5: FINE_F}[r]
            tag, updated = advance(memory, request, shift, hidden, rng)
            if updated is not None:
                live[h] = (shift, updated)
            mask = 1 if rng.getrandbits(1) else -1
            return joint.post(level, h, peer, request, tag, mask)

        p = network.pole(old.page.q, old.page.w)
        slot, request, draw = law.ticket(seed, h, r, None)
        return law.service(level, h, neighbours[slot], p, request, draw)

    return settle_pages(level, order, write, law.relay)
