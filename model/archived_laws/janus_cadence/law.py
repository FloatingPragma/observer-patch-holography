"""Compare earlier disagreements on alternate occasions at a stored contact."""

from functools import cache

from ..janus import law, network
from ..janus_carry.law import field, orient, receive
from ..janus_exchange.law import settle_pages


def contact(memory, different):
    """Emit one joint action. An immediate contact has no registers."""
    if memory is None:
        return different, None
    a, b = memory
    return a, (b ^ different, a)


def settle(level, seed, *, opening=None, launch=None, order=0, detector=None):
    """Optional preparations fix word products. The detector is (home, wait)."""
    if level not in (0, 1):
        raise ValueError(level)
    n = len(network.levels()[level][0].across)
    for mask in opening, launch:
        if mask is not None and not 0 <= mask < 1 << n:
            raise ValueError("Invalid preparation")
    if detector is not None:
        where, wait = detector
        if not 0 <= where < n or type(wait) is not int or wait < 1:
            raise ValueError("Invalid detector")

    @cache
    def inputs(r):
        return law.opening(n, seed + 100000 * r)

    memories = {}
    earlier = {}
    turn = None

    def write(h, r, old, heard, near):
        nonlocal turn
        p, settings = inputs(r)[h]
        if r:
            p = network.pole(old[-1].q, old[-1].w)
        if r == 1:
            memories[h] = [
                None if field(old) == field(heard[j]) else (False, False) for j in near
            ]
        if r < 2:
            wanted = (opening, launch)[r]
            if wanted is not None:
                settings = orient(p, settings, -1 if wanted >> h & 1 else 1)
        else:
            actions = []
            for i, j in enumerate(near):
                different = field(old) != field(heard[j])
                fire, memories[h][i] = contact(memories[h][i], different)
                x = earlier[h][i].x
                actions.append(-x if fire else x)
            settings = orient(p, settings, actions)
            earlier[h] = old

            # This one-shot instrument sees its own previous word only.
            if detector is not None and h == where and r > 2:
                if turn is None and field(old) < 0:
                    turn = r - 1 + wait
                if r == turn:
                    q, u = settings[0]
                    settings[0] = q, network.opp[u]

        pages = []
        for j, (q, u) in zip(near, settings, strict=True):
            page = law.service(level, h, j, p, q, u)
            pages.append(page)
            p = network.pole(page.q, page.w)
        word = tuple(pages)
        if r == 1:
            earlier[h] = word
        return word

    return settle_pages(level, order, write, receive)
