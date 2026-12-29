"""Two adjacent comparisons that use different axes at the middle home."""

from functools import cache
from random import Random

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import clock, law, menu, pair


@cache
def paths(level):
    if level not in (0, 1):
        raise ValueError("Unsupported path chart")
    taken = set()
    rows = []
    for h, row in enumerate(network.levels()[level][0].across.tolist()):
        free = sorted(set(row)-taken)
        if h not in taken and len(free) >= 2:
            a, b = free[:2]
            if level:
                a, b = b, a
            rows.append((a, h, b))
            taken.update(rows[-1])
    return tuple(rows)


def settle(level, seed, order, cut):
    roles = {h: edge for edge in paths(level) for h in edge}
    left = {}
    right = {}
    test = {}
    first = {}
    reset = {}

    def write(h, t, old, heard, neighbours):
        def ask(p, q, changed=False):
            table = clock.register(clock.change(menu.sharp(q).outlets, (0,))) if changed else None
            request = law.JOINT if changed else (q, 1)
            slot, selected, draw = law.ticket(seed, h, t, request, table)
            return law.service(level, h, neighbours[slot], p, selected, draw, table)

        if h in roles and t <= 5:
            a, middle, b = roles[h]
            if t == 1 and h != b:
                left[h] = old.page.x*heard[middle if h == a else a].page.x
            if t == 2 and h == middle:
                right[h] = old.page.x*heard[b].page.x
            if (t == 0 and h != b) or (t == 1 and h != a):
                peer = middle if h != middle else (a if not t else b)
                rng = Random(f"Janus path/{seed}/{middle}/{t}")
                mask = 1 if rng.getrandbits(1) else -1
                reply, (raw, accepted) = pair.opening(
                    level, seed+100000*t, h, (peer,), False, orientation=mask
                )
                bit = 1 if raw == 4 else -1
                if h != middle:
                    reset[h] = network.pole(0, bit)
                elif not t:
                    first[h] = bit, (1 if accepted == 1 else -1)
                    test[h] = 4 if reply.page.x > 0 else 5
                else:
                    i, bias = first.pop(h)
                    reset[h] = network.pole(4 if i == bit else 5, bias*i)
                return reply
            if t == 2:
                return ask(reset.pop(h), test.get(h, 0))
            if t == 3 and h == b:
                return ask(network.pole(1, old.page.x), 0)
            if t == 4 and h == middle:
                q = 11 if cut or right[h]*heard[b].page.w > 0 else 9
                return ask(network.pole(8, old.page.x), q)
            if t == 5 and h == a:
                q = 5 if left[h]*heard[middle].page.w > 0 else 7
                return ask(network.pole(7, old.page.x), q, changed=True)
        return ask(network.pole(old.page.q, old.page.w) if t else 0, 0)

    return settle_pages(level, order, write, law.relay)
