"""An isotropic angular comparison driven by the preceding contact reports."""

from random import Random

from ..janus import law as janus, network
from ..janus_carry.law import field, orient, receive
from ..janus_exchange.law import settle_pages


def signed(page):
    return network.pole(page.q, page.w)


def odd(own, incoming):
    return sum(field(own) != field(word) for word in incoming) % 2


def choices(short, control, rng):
    """True asks on the retained axis. The last gateway reads it back."""
    if not short or control:
        return rng.randrange(16) == 0, bool(short or rng.randrange(16) == 0), True
    same = rng.randrange(6) == 0
    return same, same or rng.randrange(8) >= 5, True


def questions(seed, h, p, short, control):
    kinds = choices(short, control, Random(f"interval choice/{seed}/{h}"))
    settings = []
    for k, same in enumerate(kinds):
        menu = [q for q in network.ports if janus.aligned(p, q) == same]
        q = Random(f"interval menu/{seed}/{h}/{k}").choice(menu)
        random = Random(f"shared probe/{seed}/{h}/{k}")
        u, _ = janus.exact_pole(q, iter(lambda: random.getrandbits(64), None))
        settings.append((q, u))
        x, y = janus.reports(p, q, u)
        p = network.pole(q, x*y)
    return settings


def settle(level, seed, *, order=0, launch=None, control=False, pulse=None, positions=(1,)):
    return settle_with(level, seed, order, launch, control, pulse, None, positions)


def settle_with(level, seed, order, launch, control, pulse, contact, positions, responder=None):
    """Run the same page protocol with a separate optional contact control."""
    if level not in (0, 1):
        raise ValueError(level)
    n = network.levels()[level][0].n_homes
    if pulse is not None and not 0 <= pulse < n:
        raise ValueError(pulse)
    if not positions or any(i < 1 or i > (5, 11)[level] for i in positions):
        raise ValueError(positions)
    if launch is not None and not 0 <= launch < 1 << n:
        raise ValueError(launch)
    start = janus.opening(n, seed)
    earlier = {}

    def write(h, r, old, heard, near):
        if not r:
            p, settings = start[h]
            if launch is not None:
                settings = orient(p, settings, -1 if launch >> h & 1 else 1)
        else:
            p = signed(old[-1])
            short = odd(old, heard.values())
            settings = questions(seed + 100000*r, h, p, short, control)
            prior = earlier.get(h, old)
            targets = []
            for page, j in zip(prior, near, strict=True):
                different = field(old) != field(heard[j])
                act = different if contact is None else contact(h, j, different)
                targets.append(-page.x if act else page.x)
            earlier[h] = old
            settings = orient(p, settings, targets)
            answer = responder is not None and responder(h, r, heard)
            if (pulse == h and r in positions) != answer:
                q, u = settings[0]
                settings[0] = q, network.opp[u]
        pages = []
        for j, (q, u) in zip(near, settings, strict=True):
            page = janus.service(level, h, j, p, q, u)
            pages.append(page)
            p = signed(page)
        return tuple(pages)

    return settle_pages(level, order, write, receive)
