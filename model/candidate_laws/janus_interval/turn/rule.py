"""A change in the retained direction, with three independent ordinary questions."""

from functools import cache

from ...janus import law as janus, network
from ...janus_carry.law import field, orient, receive
from ...janus_exchange.law import settle_pages
from ..law import signed


def turn(axis, p, count):
    if janus.aligned(axis, p):
        return p
    if network.side(axis, p) < 0:
        return network.opp[turn(axis, network.opp[p], count)]
    ring = network.frames.R[axis]
    return ring[(ring.index(p)+count) % 5]


def settle(level, seed, launch=None, mode="full", order=None, *, pulses=None):
    size = network.levels()[level][0].n_homes
    if mode not in ("full", "still", "parity") or (launch is not None and not 0 <= launch < 1 << size):
        raise ValueError("Invalid mode or opening")
    memory = {}
    earlier = {}

    @cache
    def inputs(t):
        return janus.opening(size, seed + 100000*t)

    def write(h, t, old, heard, near):
        p, settings = inputs(t)[h]
        if not t and launch is not None:
            settings = orient(p, settings, -1 if launch >> h & 1 else 1)
        if t:
            targets = []
            n = 0
            for j, page in zip(near, earlier.get(h, old), strict=True):
                different = field(old) != field(heard[j])
                last, span = memory.get((h, j), (different, 0))
                memory[h, j] = different, min(2, span+1) if last != different else 0
                flip = different ^ (span == 2)
                targets.append(-page.x if flip else page.x)
                n += flip
            earlier[h] = old
            steps = {"full": n, "still": 0, "parity": n % 2}[mode]
            p = turn(signed(old[1]), signed(old[2]), steps)
            settings = orient(p, settings, targets)
            if pulses and h in pulses and pulses[h](t, heard):
                q, u = settings[0]
                settings[0] = q, network.opp[u]
        pages = []
        for j, (q, u) in zip(near, settings, strict=True):
            page = janus.service(level, h, j, p, q, u)
            pages.append(page)
            p = signed(page)
        return tuple(pages)

    return settle_pages(level, seed % 3 if order is None else order, write, receive)
