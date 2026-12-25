"""Two Janus comparisons per gateway. Both ends can read the relative request."""

from functools import cache
from itertools import combinations

from ..janus import law, network
from ..janus_carry.law import field, orient, receive
from ..janus_exchange.law import settle_pages


def products(word):
    return int(field(word[:3]) < 0), int(field(word[3:]) < 0)


def message(word, k):
    return int(network.side(word[k].q, word[3 + k].q) < 0)


def route(history):
    """The centre has already heard these four products at every listed position."""
    out = []
    for i in range(3):
        others = [j for j in range(4) if j != i]
        bit = 0
        for a, b in zip(history, reversed(history), strict=True):
            for j, k in combinations(others, 2):
                bit ^= (a[j][0] & b[k][1]) ^ (a[k][0] & b[j][1])
        out.append(bit)
    return out


def outgoing(settings, first, marks):
    """Keep the request's axis. Its orientation reports the comparison."""
    return [
        (network.pole(q, (-1 if bit else 1) * network.side(page.q, q)), u)
        for (q, u), page, bit in zip(settings, first, marks, strict=True)
    ]


def packet(word, launch=False):
    """The launch carries no routing bits."""
    return (products(word)[0],) + tuple(
        message(word, i) for i in range(3) if not launch
    )


def settle(
    level, seed, *, opening=None, launch=None, order=0, reflector=None, dwell=None
):
    """Optional launch gives the two masks of negative channel products."""
    screen = network.levels()[level][0]
    n = len(screen.across)
    if reflector is not None and not 0 <= reflector < n:
        raise ValueError("Invalid reflector")
    if dwell not in (0, 1, None) or (reflector is None and dwell is not None):
        raise ValueError("Choose immediate or next-entry response at a named home")
    if launch is not None and len(launch) != 2:
        raise ValueError("Both launches are required")
    if any(v is not None and not 0 <= v < 1 << n for v in (opening, *(launch or ()))):
        raise ValueError("Preparation outside this chart")

    @cache
    def inputs(r, c):
        return law.opening(n, seed + 100000 * (2 * r + c))

    trigger = {}
    stored = {}
    history = {}

    def write(h, r, old, heard, near):
        marks = None
        wanted = [None, None]
        if r == 0 and opening is not None:
            wanted[0] = opening >> h & 1
        if r == 1:
            stored[h] = [products(old)[0] ^ products(heard[j])[0] for j in near]
            history[h] = []
            if launch is not None:
                wanted = [v >> h & 1 for v in launch]
        if r >= 2:
            seen = history[h]
            seen.append([products(heard[j]) for j in near] + [products(old)])
            marks = route(seen)
            # The centre's own change equals the sum of its three outgoing bits.
            change = 0
            if r >= 3:
                for k, peer in enumerate(near):
                    change ^= message(old, k) ^ message(
                        heard[peer], int(screen.back[h, k])
                    )
            if h == reflector:
                if dwell is None:
                    if seen[-1][3][0]:
                        trigger.setdefault(h, r)
                elif any(any(packet(word, launch=(r == 2))) for word in heard.values()):
                    trigger.setdefault(h, r + dwell)
                if trigger.get(h) == r:
                    change ^= 1
            for c in (0, 1):
                value = seen[max(0, len(seen) - 2)][3][c] ^ change
                for i, delayed in enumerate(stored[h]):
                    for row in (seen[:-1] if delayed else seen[-1:]):
                        value ^= row[3][c] ^ row[i][c]
                wanted[c] = value

        result = []
        for c in (0, 1):
            p, settings = inputs(r, c)[h]
            if r:
                last = old[3 * c + 2]
                p = network.pole(last.q, last.w)
            if c == 1:
                if not r:
                    wanted[1] = int(field(result) < 0)
                if marks is not None:
                    settings = outgoing(settings, result, marks)
            if wanted[c] is not None:
                sign = 1 - 2 * wanted[c]
                settings = orient(p, settings, sign if r < 2 else [sign] * 3)
            for j, (q, u) in zip(near, settings, strict=True):
                page = law.service(level, h, j, p, q, u)
                result.append(page)
                p = network.pole(page.q, page.w)
        return tuple(result)

    return settle_pages(level, order, write, receive)
