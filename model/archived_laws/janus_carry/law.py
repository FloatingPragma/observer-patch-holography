"""Pair successive disagreements using only the two endpoints' recorded words."""

from math import prod
from functools import cache

from ..janus import law, network
from ..janus_exchange.law import settle_pages


def field(word):
    return prod(p.x for p in word)


def receive(level, j, h, word):
    return tuple(law.relay(level, j, h, page) for page in word)


def orient(p, settings, target):
    # Reversing both signs cannot change the direction used on the next page.
    raw = []
    for q, u in settings:
        x, y = law.reports(p, q, u)
        raw.append(x)
        p = network.pole(q, x * y)
    if isinstance(target, int):
        # A controlled opening fixes the product, leaving the other two coins.
        turns = (target * raw[0] * raw[1] * raw[2], 1, 1)
    else:
        turns = tuple(raw[(i + 1) % 3] * s for i, s in enumerate(target))
    return [(q, network.pole(u, t)) for (q, u), t in zip(settings, turns, strict=True)]


def settle(level, seed, *, opening=None, launch=None, immediate=False, order=0):
    """Optional masks prepare negative first and second products by home."""
    n = len(network.levels()[level][0].across)
    for mask in opening, launch:
        if mask is not None and not 0 <= mask < 1 << n:
            raise ValueError("Invalid preparation")

    @cache
    def inputs(r):
        return law.opening(n, seed + 100000 * r)

    earlier = {}
    pending = {}

    def write(h, r, old, heard, near):
        p, settings = inputs(r)[h]
        if r:
            p = network.pole(old[-1].q, old[-1].w)
            own = field(old)
            flags = pending.setdefault(h, [False] * 3)
            signs = []
            for i, j in enumerate(near):
                different = own != field(heard[j])
                if r >= 2:
                    fire = different and (flags[i] or immediate)
                    x = earlier[h][i].x
                    signs.append(-x if fire else x)
                flags[i] ^= different
            # The launch also stands for the missing earlier signal.
            if r >= 2:
                settings = orient(p, settings, signs)
                earlier[h] = old
        if r < 2:
            mask = (opening, launch)[r]
            if mask is not None:
                settings = orient(p, settings, -1 if mask >> h & 1 else 1)
        word = []
        for peer, (q, u) in zip(near, settings, strict=True):
            page = law.service(level, h, peer, p, q, u)
            word.append(page)
            p = network.pole(page.q, page.w)
        if r == 1:
            earlier[h] = tuple(word)
        return tuple(word)

    return settle_pages(level, order, write, receive)
