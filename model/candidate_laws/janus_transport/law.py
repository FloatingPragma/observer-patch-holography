"""An ordinary sharp answer transports a separate set of six contrasts."""

from functools import cache, lru_cache
from random import Random

from ..janus import network
from ..janus_balance import law as balance, menu
from ..janus_balance.exact import Q
from ..janus_retain.law import axis, inner, question

FORWARD = (0, 1, 7, 0)
IDENTITY = tuple(network.ports)
ARMS = ("turn", "fixed", "matched")


@cache
def half(p, q):
    """Native permutation reversing the two directions and fixing their normal."""
    c = menu.dot(p, q)
    if abs(c) == 1:
        raise ValueError("A plane needs distinct axes")

    def image(r):
        a = (menu.dot(r, p) - c * menu.dot(r, q)) / (1 - c * c)
        b = menu.dot(r, q) - a * c
        return next(
            i
            for i in network.ports
            if menu.dot(i, r) - 2 * (a * menu.dot(i, p) + b * menu.dot(i, q)) == 1
        )

    return tuple(map(image, network.ports))


@lru_cache(maxsize=16384)
def carry(p, e, y):
    # Reflect at the start normal, then at the sum normal.
    c = menu.dot(p, e)
    if c == -1:
        raise ValueError("Impossible sharp reply")
    u, v = axis(p), axis(e)
    a = inner(y, u)
    factor = (a + inner(y, v)) / (1 + c)
    return tuple(
        x + 2 * a * b - factor * (b + d) for x, d, b in zip(y, u, v, strict=True)
    )


@cache
def next_frame(frame, p, q):
    return tuple(frame[j] for j in half(p, q))


def opening(level, seed):
    return tuple(
        Random(f"Janus Transport start/{seed}/{h}").randrange(12)
        for h in range(network.levels()[level][0].n_homes)
    )


def settle(level, seed, arm, order):
    if arm not in ARMS or level not in (0, 1):
        raise ValueError("Unknown screen or memory")
    last = (4, 10)[level]
    records = {}

    def instrument(h, r, old, heard):
        if not r:
            return (0, 1), None
        if r > last:
            return None, None
        path = FORWARD if h % 2 == 0 else FORWARD[::-1]
        page = old.page
        e = network.pole(page.q, page.w)
        if r == 1:
            frame = initial = IDENTITY if page.w == 1 else half(0, 1)
            y = axis(network.pole(frame[1], page.x))
        else:
            p, frame, initial, y = records[h]
            if arm == "turn":
                y = carry(p, e, y)
            if page.w == -1:
                k = (r - 2) % 3
                frame = next_frame(frame, path[k], path[k + 1])
        if e != frame[path[(r - 1) % 3]]:
            raise ValueError("Signed axis disagrees with registration")
        if r == last:
            detector = initial if arm == "matched" else frame
            return question(e, y, detector[7], Q(1))
        records[h] = e, frame, initial, y
        return (frame[path[1 + (r - 1) % 3]], 1), None

    return balance.run(level, seed, opening(level, seed), instrument, order)
