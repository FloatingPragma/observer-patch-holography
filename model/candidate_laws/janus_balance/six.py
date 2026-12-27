"""Recover the two grouped branches by splitting an unread response into certain inputs."""

from functools import cache
from itertools import combinations
from random import Random

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import clock, joint, law, menu, relation
from .exact import Q, choose

OPTIONS = tuple(t for frame in relation.FRAMES for t in frame)
INDEX = {t: i for i, t in enumerate(OPTIONS)}
WIDTH = {0: 1, 3: 2}


def inside(frame, shift, i):
    return (i ^ shift) in (0, WIDTH[frame])


def probabilities(z, frame):
    return z[4*frame:4*frame+4]


@cache
def native(t):
    return tuple(p for f in range(15) for p in relation.distribution(t, f))


@cache
def contrast(p, v, word):
    s = clock.register(clock.change(menu.sharp(v).outlets, word))
    return sum(mass*(2*(s.plus if network.side(p, w) == 1 else s.minus)[k][0]-1)
               for k, (w, mass) in enumerate(zip(menu.AXES, s.masses, strict=True))
               if mass != 0)


@cache
def changed(r, word):
    def weight(t):
        values = (contrast(r.index(t[v]), v, word) for v in menu.AXES)
        return Q(1)/4+sum(values)/8

    return tuple(weight(t) for t in OPTIONS)


@cache
def calibration(frame, anchor):
    # Find a third certain input, without a target probability.
    r = relation.FRAMES[frame][anchor]
    for word in combinations(menu.AXES, 2):
        z = changed(r, word)
        p = probabilities(z, frame)
        if p[anchor]+p[anchor ^ WIDTH[frame]] == 1 and 0 < p[anchor] < 1:
            return word, z
    raise ValueError("No independent certain change")


@cache
def flip(frame):
    # Apply the same right half turn and its conjugate on the left.
    base = relation.FRAMES[frame][0]
    right = relation.FRAMES[0][WIDTH[frame]]
    left = tuple(base[right[base.index(u)]] for u in network.ports)
    return tuple(INDEX[tuple(left[t[right[u]]] for u in network.ports)] for t in OPTIONS)


def unread(frame, z):
    return tuple((x+z[i])/2 for x, i in zip(z, flip(frame), strict=True))


def minus(z, a, v):
    return tuple(x-a*y for x, y in zip(z, v, strict=True)) if a != 0 else z


def basis(profiles):
    """Return exact echelon rows and their pivot positions."""
    rows = []
    for z in profiles:
        for i, v in rows:
            z = minus(z, z[i], v)
        i = next((k for k, x in enumerate(z) if x != 0), None)
        if i is not None:
            rows.append((i, tuple(x/z[i] for x in z)))
    return rows


@cache
def certain(frame):
    anchors = (0, 3)
    return tuple((i, native(t)) for i, t in enumerate(relation.FRAMES[frame]))+tuple(
        (i, calibration(frame, i)[1]) for i in anchors
    )


@cache
def decomposition(frame):
    # Track original columns separately as row elimination can mix both groups.
    source = certain(frame)
    rows = basis(z+tuple(Q(int(k == j)) for k in range(len(source)))
                 for j, (_, z) in enumerate(source))
    if len(rows) != 6 or any(i >= len(OPTIONS) for i, _ in rows):
        raise ValueError("Insufficient independent controls")
    return rows


@cache
def split(frame, z):
    n = len(OPTIONS)
    residue = unread(frame, z)+(Q(),)*6
    for i, row in decomposition(frame):
        residue = minus(residue, residue[i], row)
    if any(x != 0 for x in residue[:n]):
        raise ValueError("Uncalibrated response")
    pieces = [(Q(),)*n, (Q(),)*n]
    for (i, column), negative in zip(certain(frame), residue[n:], strict=True):
        j = int(inside(frame, 0, i))
        pieces[j] = minus(pieces[j], negative, column)
    return tuple(pieces)


@cache
def choices(z, request, shift):
    f, mode = request
    if mode == 1:
        return probabilities(z, f), (None,)*4
    pieces = split(f, z)
    if not inside(f, shift, 0):
        pieces = pieces[::-1]
    result = []
    for row in pieces:
        mass = sum(row[:4])
        if min(row) < 0 or any(sum(probabilities(row, i)) != mass for i in range(15)):
            raise ValueError("Invalid predicted branch")
        result.append((mass, tuple(x/mass for x in row) if mass != 0 else None))
    return tuple(zip(*result, strict=True))


def settle(level, seed, order):
    """Store a normalized response table after each grouped answer."""
    local = {}

    def write(h, t, old, heard, neighbours):
        if t and h not in local:
            p = network.pole(old.page.q, old.page.w)
            slot, request, draw = law.ticket(seed, h, t, None)
            return law.service(level, h, neighbours[slot], p, request, draw)

        rng = Random(f"Janus group/{seed}/{h}/{t}")
        peer = rng.choice(neighbours)
        if t == 0:
            inputs = rng.randrange(12), rng.randrange(12)
            reply = joint.joint_reply(level, h, peer, *inputs, rng, (0, 1))
            j = reply.page.q
            local[h] = j ^ 1, native(OPTIONS[j])
            return reply
        shift, z = local.pop(h)
        request = (3, -1) if t == 1 else (0, -1)
        if t == 3:
            request = rng.choice(((0, 1), (3, 1), (3, -1)))
        if t == 5:
            request = 0, 1
        weights, next_rows = choices(z, request, shift)
        tag = choose(weights, iter(lambda: rng.getrandbits(64), None))
        if next_rows[tag] is not None:
            local[h] = shift, next_rows[tag]
        mask = 1 if rng.getrandbits(1) else -1
        return joint.post(level, h, peer, request, tag, mask)

    return settle_pages(level, order, write, law.relay)
