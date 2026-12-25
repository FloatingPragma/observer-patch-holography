"""An incomplete comparison changes the local frame for subsequent requests."""

from functools import cache, lru_cache
from random import Random

from ..janus import network
from ..janus_balance import law as balance, menu
from ..janus_balance.exact import Q, ROOT

G = ROOT / 5
T = 2 * G


@cache
def axis(q):
    return tuple(menu.dot(i, q) for i in menu.AXES)


def inner(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True)) / 2


@lru_cache(maxsize=4096)
def update(state, q, w, strength=G):
    """The optimum for a native weak question, including the two endpoints."""
    if w not in (-1, 1) or q not in network.ports:
        raise ValueError("Invalid answer")
    if strength == 0:
        return state
    if strength == 1:
        if inner(state, axis(q)) == -w:
            raise ValueError("Impossible sharp answer")
        return axis(network.pole(q, w))
    if strength != G:
        raise ValueError("Use a registered comparison")
    u = axis(q)
    z = inner(state, u)
    factor = (1 - T) * z + w * G
    return tuple(
        (T * a + factor * b) / (1 + w * G * z) for a, b in zip(state, u, strict=True)
    )


@lru_cache(maxsize=4096)
def bisector(p, state):
    """An axis of a half turn taking the last signed tag into the retained frame."""
    e = axis(p)
    v = tuple(a + b for a, b in zip(e, state, strict=True))
    if inner(v, v) == 0:
        j = next(i for i in menu.AXES if abs(menu.dot(i, p)) != 1)
        v = tuple(a - menu.dot(j, p) * b for a, b in zip(axis(j), e, strict=True))
    return v


def turn(p, state, direction):
    if state == axis(p):
        return direction
    v = bisector(p, state)
    c = 2 * inner(v, direction) / inner(v, v)
    return tuple(c * a - b for a, b in zip(v, direction, strict=True))


@lru_cache(maxsize=8192)
def question(p, state, q, strength):
    if strength not in (0, G, 1):
        raise ValueError("Use a registered comparison")
    if strength == 1 and state == axis(p):
        return balance.JOINT, menu.sharp(q)
    direction = turn(p, state, axis(q))
    rows = tuple(
        menu.Outlet(
            (q, w), Q(1) / 2, tuple(w * strength * x / (2 * menu.H) for x in direction)
        )
        for w in (1, -1)
    )
    return balance.JOINT, menu.compile_menu(rows)


def opening(level, seed):
    return tuple(
        Random(f"Janus Retain start/{seed}/{h}").randrange(12)
        for h in range(network.levels()[level][0].n_homes)
    )


def request(seed, h, r, double):
    i = 1 if double and r == 2 else r
    return Random(f"Janus Retain request/{seed}/{h}/{i}").randrange(12)


@lru_cache(maxsize=1024)
def correction(table, sign):
    """Raise the inverse branch to its largest possible load. The other
    branch is now sharp. Keep the same outlet order and the request code.
    """
    branch = table.outlets[0 if sign == -1 else 1]
    scale = Q(2) / (1 + G)
    undo = menu.Outlet(
        branch.tag, scale * branch.load, tuple(scale * x for x in branch.flow)
    )
    failed = menu.remainder([undo], (branch.tag[0], sign))
    return menu.compile_menu((undo, failed) if sign == -1 else (failed, undo))


def settle(level, seed, double, order, *, correct=False):
    if correct and not double:
        raise ValueError("A correction needs a second comparison")
    retained = {}
    first_sign = {}
    last = 1 + int(double)

    def instrument(h, r, old, heard):
        q = request(seed, h, r, double)
        if r == 0 or r > last + 1:
            return (q, 1), None
        page = old.page
        p = network.pole(page.q, page.w)
        state = axis(p) if r == 1 else update(retained[h], page.q, page.w)
        if correct:
            if r == 2:
                first_sign[h] = page.w
            elif r == 3 and first_sign[h] == page.w:
                # The failure branch was sharp. Its tag is now the input.
                state = axis(p)
        retained[h] = state
        code, table = question(p, state, q, G if r <= last else Q(1))
        if correct and r == 2:
            table = correction(table, page.w)
        return code, table

    return balance.run(level, seed, opening(level, seed), instrument, order)
