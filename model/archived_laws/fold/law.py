"""Fold. Immutable delivered signs and their physical questions are the memory."""

from fractions import Fraction as Q
from math import lcm
from random import Random

from .frames import move, ports
from .instrument import blank, expose

X, Y, Z = axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
key = (6, 0)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def scale(c, u):
    return tuple(c * x for x in u)


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def replace(word, i, value):
    return word[:i] + (value,) + word[i + 1 :]


def triple(v):
    assert not any(isinstance(x, float) for x in v)
    return tuple(int(x) for x in scale(lcm(*(q.denominator for q in v)), v))


def cube(rng, prev):
    """One further dyadic cube, keeping boundary cells until certified."""
    b, cell = prev or (0, (0, 0, 0))
    b += 32
    cell = tuple((i << 32) + rng.getrandbits(32) for i in cell)
    return b, cell


def certify(part, r, d):
    b, cell = part
    m = tuple(2 * j + 1 - (1 << b) for j in cell)
    n = dot(m, m)
    delta = 2 * sum(map(abs, m)) + 3
    if n - delta > (1 << (2 * b)):
        return False
    if n + delta >= (1 << (2 * b)) or n <= delta:
        return None
    p, a = dot(m, r), dot(m, d)
    e = sum(map(abs, r))
    if abs(p) <= e or abs(a) <= sum(map(abs, d)):
        return None
    return (
        Q((abs(p) - e) ** 2, n + delta),
        Q((abs(p) + e) ** 2, n - delta),
        1 if p > 0 else -1,
        1 if a > 0 else -1,
    )


def compete(tag, r, d, reverse):
    """The lower bid erases the winner when it exceeds the retained fraction."""
    assert dot(d, d) == 1
    strength = dot(r, r)
    v = triple(r if strength else X)
    direction = triple(d)
    streams = [Random(f"fold/{tag}/{i}") for i in range(2)]
    parts = [None, None]
    dropped = [0, 0]
    while True:
        result = [None, None]
        for i in (1, 0) if reverse else (0, 1):
            while True:
                parts[i] = cube(streams[i], parts[i])
                result[i] = certify(parts[i], v, direction)
                if result[i] is not False:
                    break
                dropped[i] += 1
                parts[i] = None
        if any(t is None for t in result):
            continue
        for i, j in ((0, 1), (1, 0)):
            win, lose = result[i], result[j]
            if win[0] <= lose[1]:
                continue
            if lose[1] < strength * win[0]:
                choice = win[2] * win[3]
            elif lose[0] > strength * win[1]:
                choice = lose[3]
            else:
                continue
            return choice, (parts, dropped)


def issue(screen, previous=None):
    _, adj, _, _, sides, _ = screen
    parent = {(k[0], g, h): k for k, (g, h) in (previous or {}).items()}
    desk, addresses = {}, {}
    for (a, b), g in sides.items():
        h = sides[b, a]
        k = parent.get((a, g // 4, h // 4), (a, b))
        assert k not in addresses and h in adj[g]
        addresses[k] = (a, b)
        desk[k] = (g, h)
    if previous:
        assert all(tuple(i // 4 for i in desk[k]) == v for k, v in previous.items())
    return (*screen[:-1], addresses), desk


def rechart(word, f, g):
    return tuple(move(x, f, g) for x in word)


def transport(slots, f, g):
    return tuple(rechart(x, f, g) for x in slots)


def receive(book, k, slots):
    if k in book:
        if book[k] != slots:
            raise ValueError("inconsistent duplicate")
        return False
    book[k] = slots
    return True


def publish(screen, commands, setting, reverse=False):
    """One-shot local operations, two corner waves and seam publication to quiescence."""
    _, adj, F, at, sides, addresses = screen

    def order(xs):
        return sorted(xs, reverse=reverse)

    homes = order(adj)
    books = {h: {} for h in homes}
    readings = {}
    history = {h: [] for h in homes}
    for k in order(commands):
        a = k[0]
        e = addresses[k]
        owners = (sides[e], sides[e[::-1]])
        assert owners[1] in adj[owners[0]]
        # The two preparations meet at the marked seam, before either decides.
        local = tuple(
            expose(F[h, a], v, setting)
            for h, v in zip(owners, commands[k], strict=True)
        )
        offers = tuple(
            rechart(w, F[h, a], ports) for h, w in zip(owners, local, strict=True)
        )
        if offers[0] != offers[1]:
            raise ValueError("The two authors disagree")
        slots = offers
        if slots[0] == blank:
            continue
        readings[k] = (owners, local)
        for h in owners:
            receive(books[h], k, transport(slots, ports, F[h, a]))
    if not readings:
        return readings, history

    def add(wave, delta, corner):
        for h in homes:
            if delta[h]:
                history[h].append(
                    (
                        wave,
                        {
                            k: transport(slots, F[h, k[0]], ports) if corner else slots
                            for k, slots in delta[h].items()
                        },
                    )
                )

    add(0, books, True)

    def advance(front, corner):
        delta = {h: {} for h in homes}
        for h in homes:
            for j in order(adj[h]):
                for k in order(front[h]):
                    a = k[0]
                    if corner and a not in at[j]:
                        continue
                    x = front[h][k]
                    if corner:
                        x = transport(x, F[h, a], F[j, a])
                    if receive(books[j], k, x):
                        delta[j][k] = x
        return delta

    front = {h: dict(b) for h, b in books.items()}
    for wave in (1, 2):
        front = advance(front, True)
        add(wave, front, True)
    # Export each local archive into the comparison alphabet, only after
    # the two contact rounds. No central result or recipient list is sent.
    books = {
        h: {k: transport(x, F[h, k[0]], ports) for k, x in b.items()}
        for h, b in books.items()
    }
    front = {h: dict(b) for h, b in books.items()}
    while any(front.values()):
        front = advance(front, False)
        wave += 1
        add(wave, front, False)
    return readings, history


def read(log, through=None):
    book = {}
    for wave, arrivals in log:
        if through is None or wave <= through:
            for k, slots in arrivals.items():
                if not receive(book, k, slots):
                    raise ValueError("duplicate in incremental record")
    return book
