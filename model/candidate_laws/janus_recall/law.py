"""A contact can act upon agreement after hearing a disagreement."""

from functools import cache
from ..janus import law, network
from ..janus_exchange.law import settle_pages
from ..janus_carry.law import field, receive, orient


def settle(level, seed, *, opening=None, launch=None, order=0):
    n = len(network.levels()[level][0].across)
    for mask in opening, launch:
        if mask is not None and not 0 <= mask < 1 << n:
            raise ValueError("Invalid preparation")

    @cache
    def inputs(r):
        return law.opening(n, seed + 100000 * r)

    earlier = {}
    accounts = {}

    def write(h, r, old, heard, near):
        p, settings = inputs(r)[h]
        if r:
            p = network.pole(old[-1].q, old[-1].w)
        if r == 1:
            accounts[h] = [int(field(old) != field(heard[j])) for j in near]
        if r < 2:
            wanted = (opening, launch)[r]
            if wanted is not None:
                settings = orient(p, settings, -1 if wanted >> h & 1 else 1)
        else:
            target = []
            for i, j in enumerate(near):
                different = field(old) != field(heard[j])
                state = accounts[h][i]
                fire = different if state == 0 else state == 2
                if different:
                    accounts[h][i] = (0, 2, 1)[state]
                x = earlier[h][i].x
                target.append(-x if fire else x)
            settings = orient(p, settings, target)
            earlier[h] = old
        word = []
        for j, (q, u) in zip(near, settings, strict=True):
            page = law.service(level, h, j, p, q, u)
            p = network.pole(page.q, page.w)
            word.append(page)
        if r == 1:
            earlier[h] = tuple(word)
        return tuple(word)

    return settle_pages(level, order, write, receive)
