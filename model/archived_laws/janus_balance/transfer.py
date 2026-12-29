"""An opening label kept for scoring, followed by two transfers of fresh reports."""

from dataclasses import replace
from functools import cache
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, clock, law, menu
from .exact import Q

PATHS = tuple((a, s, b) for s, a, b in clock.GROUPS)
SOURCES = frozenset(a for a, s, b in PATHS)
UPSTREAM = {h: (up, r) for a, s, b in PATHS for h, up, r in ((s, a, 2), (b, s, 4))}
START = (0,) * 20


@cache
def opening():
    return menu.compile_menu(
        menu.Outlet((p, 1), Q(1) / 12, (Q(),) * 6) for p in network.ports
    )


@cache
def register(d):
    # The input is still 0, so the positive outcome is certain.
    return menu.compile_menu(
        replace(row, tag=(d, row.tag[1])) for row in menu.sharp(0).outlets
    )


def settle(seed, repeat, order):
    last = {}

    def instrument(h, r, old, heard):
        if h in SOURCES:
            return (law.JOINT, opening()) if r == 0 else (None, None)
        if h in UPSTREAM:
            upstream, at = UPSTREAM[h]
            if r == at:
                offer = heard[upstream].page
                last[h] = offer.q
                return law.JOINT, register(network.pole(offer.q, offer.w))
            if r > at:
                return ((last[h], 1) if r == at + 1 and repeat else None), None
        return (0, 1), None

    return law.run(0, seed, START, instrument, order)


def replay(seed, repeat, books):
    def instrument(h, r, book):
        if not r and h in SOURCES:
            return law.JOINT, opening()
        if h in UPSTREAM:
            up, k = UPSTREAM[h]
            if r < k:
                return (0, 1), None
            offer = dict(book[k].received)[up].page
            if r == k:
                check(book[k - 1].reply.page.w == 1)
                return law.JOINT, register(
                    offer.q if offer.w == 1 else network.opp[offer.q]
                )
            if r == k + 1 and repeat:
                return (offer.q, 1), None
        elif h not in SOURCES:
            return (0, 1), None
        return None, None

    check(audit.independent(0, seed, START, books, protocol=instrument) == 5)


def decide(offer, reading):
    # No opening, other receipts or random choice are available to this rule.
    d = network.pole(offer.q, offer.w)
    return network.side(d, reading.q), reading.w


def outcomes(books, a, s, b):
    for h, up, k in ((s, a, 2), (b, s, 4)):
        book = books[h]
        offer = dict(book[k].received)[up].page
        prepared = book[k].reply.page
        check(prepared.w == 1 and prepared.q == network.pole(offer.q, offer.w))
        reading = book[k + 1].reply.page
        guess, fresh = decide(offer, reading)
        # Only the scorer opens the preparation record copied into this book.
        label = next(report.page for entry in book for j, report in entry.new if j == a)
        check(label.w == 1 and label == books[a][0].reply.page)
        p = label.q
        if p in (reading.q, network.opp[reading.q]):
            truth = 1 if reading.q == p else -1
            yield k // 2 - 1, guess == truth, fresh == truth, network.side(
                p, reading.q
            ) == truth


def block(repeat):
    seed0 = 14212000 if repeat else 14210000
    sha = sha256()
    rows = [[0, 0, 0, 0] for _ in range(2)]
    for seed in range(seed0, seed0 + 1536):
        books = settle(seed, repeat, seed % 3)
        replay(seed, repeat, books)
        sha.update(bytes.fromhex(digest(books)))
        for path in PATHS:
            for i, guess, fresh, leaked in outcomes(books, *path):
                for k, v in enumerate((1, guess, fresh, leaked)):
                    rows[i][k] += int(v)
    return dict(
        seed=seed0, books=1536, repeat=repeat, hops=rows, sha256=sha.hexdigest()
    )


def survey():
    return dict(
        atlas=network.levels()[0][1].mesh[0]["native_sha256"],
        blocks=[block(x) for x in (False, True)],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
