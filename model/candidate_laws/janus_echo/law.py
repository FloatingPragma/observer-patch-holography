"""A local probe orientation chosen from the last recorded disagreements."""

from math import prod
from random import Random

from ..janus import law, network
from ..janus_exchange.law import settle_pages

ARMS = ("echo", "still", "free", "reverse")


def field(word):
    return prod(p.x for p in word)


def next_port(page):
    return network.pole(page.q, page.w)


def draw(seed, h, r):
    # The same independent stream labels as a fresh Janus run at this index.
    s = seed + 100000 * r
    rng = Random(f"two reports/{s}/{h}")
    opening = rng.randrange(12)
    settings = []
    for i in range(3):
        q, _, _ = (rng.randrange(12) for _ in range(3))
        private = Random(f"shared probe/{s}/{h}/{i}")
        u, _ = law.exact_pole(q, iter(lambda: private.getrandbits(64), None))
        settings.append((q, u))
    return opening, settings


def orient(p, settings, earlier, old, heard, near, feedback):
    # The provisional signs are private. Reversing both never changes
    # a verdict, so the three comparisons have the same successive inputs.
    provisional = []
    for q, u in settings:
        x, y = law.reports(p, q, u)
        provisional.append(x)
        p = network.pole(q, x * y)
    own = field(old)
    adjusted = []
    for i, ((q, u), peer) in enumerate(zip(settings, near, strict=True)):
        agreement = own * field(heard[peer]) if feedback else 1
        factor = provisional[(i + 1) % 3] * earlier[i].x * agreement
        adjusted.append((q, network.pole(u, factor)))
    return adjusted


def receive(level, j, h, word):
    return tuple(law.relay(level, j, h, page) for page in word)


def settle(level, seed, arm="echo", order=0):
    if arm not in ARMS:
        raise ValueError(arm)
    preceding = {}

    def write(h, r, old, heard, near):
        p, settings = draw(seed, h, r)
        if r:
            p = next_port(old[-1])
            if arm != "free":
                settings = orient(
                    p, settings, preceding.get(h, old), old, heard, near, arm != "still"
                )
            preceding[h] = old
        elif arm == "reverse" and h == 0:
            q, u = settings[0]
            settings[0] = q, network.opp[u]
        word = []
        for peer, (q, u) in zip(near, settings, strict=True):
            page = law.service(level, h, peer, p, q, u)
            word.append(page)
            p = next_port(page)
        return tuple(word)

    return settle_pages(level, order, write, receive)
