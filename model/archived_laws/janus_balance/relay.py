"""Two frequency-calibrated dials on an out-and-back channel of Janus Balance."""

from dataclasses import replace
from functools import cache
from hashlib import sha256
import json
from math import log, sqrt

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, clock, fringe, law, menu
from .exact import Q

PAIRS = (
    (0, 1),
    (2, 8),
    (3, 4),
    (5, 7),
    (6, 11),
    (9, 15),
    (10, 16),
    (12, 13),
    (14, 17),
    (18, 19),
)
ROLES = {
    h: (other, side)
    for a, b in PAIRS
    for side, (h, other) in enumerate(((a, b), (b, a)))
}
PORT = (0, 8)
START = tuple(PORT[ROLES[h][1]] for h in range(20))
WORDS = ((0, 1), (8, 9))
SEND = (0, 1, 2)
BOOKS = 160
N = BOOKS * len(PAIRS)
EPS = sqrt(2 * log(144 / 0.05) / N)


@cache
def opening(side, delta):
    word = WORDS[side]
    return clock.change(
        menu.sharp(PORT[side]).outlets,
        (word if delta >= 0 else word[::-1]) * abs(delta),
    )


@cache
def setting(rows, flag):
    if flag:
        rows = tuple(replace(r, tag=(network.opp[r.tag[0]], r.tag[1])) for r in rows)
    return clock.register(rows)


def marked(reply, side):
    return reply.page.q == network.opp[PORT[side]]


def settle(seed, arm, offset, order, send=SEND, *, turns=1):
    rows = {h: opening(side, -offset * turns) for h, (_, side) in ROLES.items()}
    pending = set()
    seen = dict.fromkeys(ROLES, 0)

    def local(h, r, old, heard):
        peer, side = ROLES[h]
        if heard:
            rows[h] = clock.change(rows[h], WORDS[side] * turns)
        if side == 0:
            flag = r in send
        else:
            flag = h in pending
            pending.discard(h)
            if heard and marked(heard[peer], 0):
                seen[h] += 1
                if arm == 2 and seen[h] == 3:
                    rows[h] = clock.change(rows[h], WORDS[side] * turns)
                if arm == 1 and seen[h] > 1:
                    pending.add(h)
                else:
                    flag = True
        return law.JOINT, setting(rows[h], flag)

    return law.run(0, seed, START, local, order)


def replay(seed, arm, offset, books, send=SEND, *, turns=1):
    def instrument(h, r, book):
        peer, side = ROLES[h]
        if not side:
            return law.JOINT, setting(opening(0, turns * (r - offset)), r in send)
        arrivals = [
            j for j in range(1, r + 1) if marked(dict(book[j].received)[peer], 0)
        ]
        due = [j + int(arm == 1 and k > 0) for k, j in enumerate(arrivals)]
        delta = r - offset + int(arm == 2 and len(arrivals) >= 3)
        return law.JOINT, setting(opening(1, turns * delta), r in due)

    check(audit.independent(0, seed, START, books, protocol=instrument) == 5)


def read(book, peer, side):
    previous = 1
    outgoing = []
    incoming = []
    for entry in book:
        reply = entry.reply
        heard = dict(entry.received)
        arrived = peer in heard and marked(heard[peer], 1 - side)
        if reply is None:
            check(not arrived)
            continue
        value = previous * reply.page.w
        if arrived:
            incoming.append(value)
        if marked(reply, side):
            outgoing.append(value)
        previous = reply.page.w * (-1 if marked(reply, side) else 1)
    return outgoing, incoming


def readings(books, a, b):
    send, back = read(books[a], b, 0)
    turn, arrival = read(books[b], a, 1)
    return list(zip(send, arrival, turn, back, strict=True))


def block(arm, offset, *, double=False):
    turns = 2 if double else 1
    start = (
        14205000 + BOOKS * (6 * arm + offset)
        if double
        else 14203000 + BOOKS * (2 * arm + offset)
    )
    totals = [[0] * 4 for _ in SEND]
    sha = sha256()
    for seed in range(start, start + BOOKS):
        books = settle(seed, arm, offset, seed % 3, turns=turns)
        replay(seed, arm, offset, books, turns=turns)
        sha.update(bytes.fromhex(digest(books)))
        for a, b in PAIRS:
            for dest, values in zip(totals, readings(books, a, b), strict=True):
                for i, x in enumerate(values):
                    dest[i] += x
    return dict(
        seed=start,
        books=BOOKS,
        arm=arm,
        offset=offset,
        sums=totals,
        sha256=sha.hexdigest(),
    )


def survey(double=False):
    return dict(
        atlas=network.levels()[0][1].mesh[0]["native_sha256"],
        blocks=[
            block(j, i, double=double)
            for j in range(3)
            for i in range(6 if double else 2)
        ],
    )


def means(n):
    return tuple(fringe.real(fringe.cosine(Q(-3) / 5, n - k)) for k in (0, 1))


def possibilities(x, y):
    # The detector has no event identity or arm information here.
    return [
        n
        for n in range(6)
        if max(abs(x / N - means(n)[0]), abs(y / N - means(n)[1])) <= EPS
    ]


def recover(first, second):
    return [
        [possibilities(x, y) for x, y in zip(a, b, strict=True)]
        for a, b in zip(first, second, strict=True)
    ]


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
