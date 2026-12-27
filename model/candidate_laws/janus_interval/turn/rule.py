"""A change in the retained direction, with three independent ordinary questions."""

from functools import cache
from math import prod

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


def reverse(memory, key, different):
    last, span = memory.get(key, (different, 0))
    memory[key] = different, min(2, span+1) if last != different else 0
    return different ^ (span == 2)


def settle(level, seed, launch=None, mode="full", order=None, *, pulses=None, instruments=None):
    write = writer(level, seed, launch, mode, pulses=pulses, instruments=instruments)
    return settle_pages(level, seed % 3 if order is None else order, write, receive)


def writer(level, seed, launch, mode, *, pulses=None, instruments=None):
    """Make a fresh word writer. A detector can turn the input for one reading."""
    size = network.levels()[level][0].n_homes
    if instruments is not None and (pulses is not None or len(instruments) != size):
        raise ValueError("Choose one instrument per home or the original pole pulses")
    if mode not in ("full", "still", "parity", "shared", "local"):
        raise ValueError("Invalid turn rule")
    if launch is not None and not 0 <= launch < 1 << size:
        raise ValueError("Invalid mode or opening")
    memory = {}
    earlier = {}
    pointers = {}

    @cache
    def inputs(t):
        return janus.opening(size, seed + 100000*t)

    def write(h, t, old, heard, near, offset=0):
        p, settings = inputs(t)[h]
        if not t and launch is not None:
            settings = orient(p, settings, -1 if launch >> h & 1 else 1)
        if t:
            targets = []
            n = 0
            for j, page in zip(near, earlier.get(h, old), strict=True):
                different = field(old) != field(heard[j])
                flip = reverse(memory, (h, j), different)
                targets.append(-page.x if flip else page.x)
                if mode in ("shared", "local"):
                    question = heard[j][1].q if mode == "shared" else old[0].q
                    n += flip and not janus.aligned(old[1].q, question)
                else:
                    n += flip
            earlier[h] = old
            if mode in ("shared", "local"):
                axis, pointer = pointers.get(h, (signed(old[1]), signed(old[2])))
                p = turn(axis, pointer, n)
                pointers[h] = axis, p
                if offset:
                    p = turn(axis, p, offset)
            else:
                steps = {"full": n, "still": 0, "parity": n % 2}[mode]
                p = turn(signed(old[1]), signed(old[2]), steps)
            if instruments is not None:
                settings = instruments[h].prepare(t, old, heard, settings, prod(targets))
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

    return write
