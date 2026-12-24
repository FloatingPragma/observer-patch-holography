"""Two local detectors change setting when a neighbouring source reports a minus."""

from functools import cache
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from ..janus_exchange.law import settle_pages
from . import audit, echo, law, menu

GROUPS = ((0, 5, 2), (1, 3, 6), (8, 9, 13), (10, 16, 11), (14, 7, 15), (19, 18, 17))
OFFSETS = (1, 1, 2, 2, 4, 4)
WORDS = ((0, 1), (0, 1, 4, 5))
PORTS = (0, 4)
SOURCES = frozenset(h for h, a, b in GROUPS)
ROLES = {
    h: (s, kind, t)
    for (s, a, b), t in zip(GROUPS, OFFSETS, strict=True)
    for kind, h in enumerate((a, b))
}
START = tuple(PORTS[ROLES[h][1]] if h in ROLES else 0 for h in range(20))


@cache
def change(rows, word):
    for i in word:
        rows = echo.change(rows, i)
    return rows


@cache
def at(kind, offset):
    rows = menu.sharp(PORTS[kind]).outlets
    word = WORDS[kind]
    if offset < 0:
        word = word[::-1]
    return change(rows, word * abs(offset))


@cache
def register(rows):
    return menu.compile_menu(rows)


def settle(seed, repeat, order):
    settings = {h: at(kind, -t) for h, (_, kind, t) in ROLES.items()}

    def write(h, r, old, heard, neighbours):
        direction = START[h] if not r else network.pole(old.page.q, old.page.w)
        registered = None
        request = None
        if h in ROLES:
            source, kind, _ = ROLES[h]
            if r and heard[source].page.w < 0:
                settings[h] = change(settings[h], WORDS[kind])
            registered = register(settings[h])
            request = law.JOINT
        elif repeat and r and h in SOURCES:
            request = old.request
        slot, request, draw = law.ticket(seed, h, r, request, registered)
        return law.service(0, h, neighbours[slot], direction, request, draw, registered)

    return settle_pages(0, order, write, law.relay)


def replay(seed, repeat, books):
    def instrument(h, r, book):
        if h in ROLES:
            source, kind, t = ROLES[h]
            n = sum(
                dict(entry.received)[source].page.w < 0 for entry in book[1 : r + 1]
            )
            return law.JOINT, register(at(kind, n - t))
        return (book[0].reply.request if repeat and h in SOURCES and r else None), None

    check(audit.independent(0, seed, START, books, protocol=instrument) == 5)


def read(book, a, b):
    # This function gets just the two deliveries. The source pages stay hidden.
    prior, final = map(dict, book)

    def sign(h):
        return prior[h].page.w * final[h].page.w

    x, y = sign(a), sign(b)
    return x, y, x * y


def block(repeat):
    seed0 = 14197000 if repeat else 14196000
    sha = sha256()
    moments = [[0] * 3 for _ in GROUPS]
    counts = [[0] * 6 for _ in GROUPS]
    for seed in range(seed0, seed0 + 512):
        books = settle(seed, repeat, seed % 3)
        replay(seed, repeat, books)
        sha.update(bytes.fromhex(digest(books)))
        for i, (s, a, b) in enumerate(GROUPS):
            source = books[s]
            signs = read((source[-2].received, source[-1].received), a, b)
            for k, value in enumerate(signs):
                moments[i][k] += value
            n = sum(entry.reply.page.w < 0 for entry in source[:-2])
            counts[i][n] += 1
    return dict(
        repeat=repeat,
        start=seed0,
        books=512,
        sha256=sha.hexdigest(),
        signs=moments,
        counts=counts,
    )


def survey():
    return dict(
        atlas=network.levels()[0][1].mesh[0]["native_sha256"],
        blocks=[block(x) for x in (False, True)],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
