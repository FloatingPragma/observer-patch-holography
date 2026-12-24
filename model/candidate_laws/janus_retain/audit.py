"""An independent prefix calculation for the repeated-axis experiment."""

from functools import lru_cache
from math import prod
from random import Random

from ..janus import network
from ..janus_balance import audit, menu, law as balance
from ..janus_balance.exact import Q, ROOT
from ..janus_exchange.audit import check


@lru_cache(maxsize=4096)
def coordinate(p, q, signs, i):
    g = ROOT / 5
    left, right = (prod((1 + s * w * g for w in signs), start=Q(1)) for s in (1, -1))
    mean, delta = (left + right) / 2, (left - right) / 2
    z = menu.dot(p, q)
    perpendicular = menu.dot(i, p) - menu.dot(i, q) * z
    return (
        (mean * z + delta) * menu.dot(i, q) + perpendicular * prod(2 * g for w in signs)
    ) / (mean + delta * z)


@lru_cache(maxsize=8192)
def expected(p, q, signs, i, weak, correct=False):
    # Compute each matrix element of the change of frame directly from the
    # subspace Gram matrix. No state update, vector rotation or private choices.
    e = p if not signs else network.pole(q, signs[-1])
    if correct and len(signs) == 2 and sum(signs) != 0:
        return balance.JOINT, menu.sharp(i)
    return from_contrasts(
        e,
        i,
        weak,
        lambda k: coordinate(p, q, signs, k),
        signs[0] if correct and len(signs) == 1 else None,
    )


def from_contrasts(e, i, weak, read, correction=None):
    """Compile the replay from six projections calculated by a separate reader."""
    y = read(e)

    def projection(k):
        if y == 1:
            return menu.dot(k, i)
        if y == -1:
            j = next(a for a in menu.AXES if a not in (e, network.opp[e]))

            def transverse(s):
                return menu.dot(j, s) - menu.dot(j, e) * menu.dot(e, s)

            return 5 * transverse(i) * transverse(k) / 2 - menu.dot(k, i)

        def along(s):
            return menu.dot(e, s) + read(s)

        return along(k) * along(i) / (1 + y) - menu.dot(k, i)

    scale = (ROOT / 5 if weak else Q(1)) / (2 * menu.H)
    load = Q(1) / 2
    if correction is not None:
        g = ROOT / 5
        scale = g / ((1 + g) * menu.H)
        load = (g if correction == 1 else Q(1)) / (1 + g)
    row = menu.Outlet((i, 1), load, tuple(projection(k) * scale for k in menu.AXES))
    return balance.JOINT, menu.compile_menu((row, menu.remainder([row], (i, -1))))


def replay(level, seed, double, books, *, correct=False):
    def instrument(h, r, book):
        def draw(k):
            return Random(f"Janus Retain request/{seed}/{h}/{k}").randrange(12)

        i = draw(1 if r == 2 and double else r)
        if not r or r > 2 + int(double):
            return (i, 1), None
        first = book[0].reply.page
        p = first.q if first.w == 1 else network.opp[first.q]
        signs = tuple(entry.reply.page.w for entry in book[1:r])
        return expected(p, draw(1), signs, i, r <= 1 + int(double), correct)

    initial = tuple(
        Random(f"Janus Retain start/{seed}/{h}").randrange(12)
        for h in range(len(books))
    )
    end = audit.independent(level, seed, initial, books, protocol=instrument)
    check(end == (5, 11)[level])
