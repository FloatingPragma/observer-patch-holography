"""Audit only from the public prefix, using the ordered rings for relabelling."""

from functools import cache

from ..janus import network
from ..janus_balance import audit, menu
from ..janus_exchange.audit import check
from ..janus_retain.audit import from_contrasts
from . import law


@cache
def flip(p, q):
    # The orientation of the source and destination rings fixes every port.
    opposite = network.opp
    near = network.frames.R
    if q not in near[p]:
        q = opposite[q]
    i = near[p].index(q)
    j = near[opposite[p]].index(opposite[q])
    table = {p: opposite[p], opposite[p]: p}
    for t in range(5):
        a, b = near[p][(i + t) % 5], near[opposite[p]][(j + t) % 5]
        table[a] = b
        table[opposite[a]] = opposite[b]
    return tuple(table[k] for k in network.ports)


@cache
def expected(path):
    # Rodrigues' formula on a positive path. It is independent of every
    # decision sign in the registered coordinates.
    vector = tuple(menu.dot(1, k) for k in network.ports)
    for p, q in zip(path[:-1], path[1:], strict=True):

        def cross(x):
            return tuple(
                x[p] * menu.dot(q, k) - x[q] * menu.dot(p, k) for k in network.ports
            )

        v = cross(vector)
        w = cross(v)
        vector = tuple(
            a + b + c / (1 + menu.dot(p, q))
            for a, b, c in zip(vector, v, w, strict=True)
        )
    return vector


@cache
def final(path, first, frame, sign, arm):
    readout = first if arm == "matched" else frame
    vec = expected(path) if arm == "turn" else expected((0,))
    turn = frame if arm == "turn" else first
    return from_contrasts(
        frame[0], readout[7], False, lambda k: sign * vec[turn.index(k)]
    )


def replay(level, seed, books, arm):
    def instrument(h, r, book):
        if r == 0:
            return (0, 1), None
        cycle = (0, 7, 1) if h % 2 else (0, 1, 7)
        path = cycle * (3 if level else 1) + (0,)
        if r > len(path):
            return None, None
        opening = book[0].reply.page
        frame = first = tuple(network.ports) if opening.w == 1 else flip(0, 1)
        for t in range(1, r):
            if book[t].reply.page.w == -1:
                change = flip(path[t - 1], path[t])
                frame = tuple(frame[k] for k in change)
        if r < len(path):
            return (frame[path[r]], 1), None
        return final(path, first, frame, opening.x, arm)

    end = audit.independent(
        level, seed, law.opening(level, seed), books, protocol=instrument
    )
    check(end == (5, 11)[level])
