"""Audit only from the actual words delivered to the named home."""

from hashlib import sha256
import json
from pathlib import Path

from ...janus import network
from ...janus_carry.trial import check, encoded, neighbours
from ...janus_echo.reader import distances
from .. import law, stationary
from . import rule

RECORD = Path(__file__).with_name("results.json")
PANELS = [(0, 0), (0, (1 << 20)-1), (1, 0), (1, (1 << 80)-1), (1, stationary.MARKS)]


def alignment(words):
    rows = []
    for before, current in zip(words, words[1:]):
        p = law.signed(before[-1])
        row = []
        for page in current:
            row.append(int(network.side(p, page.q) > 0))
            p = law.signed(page)
        rows.append(tuple(row))
    return tuple(rows)


def decode(symbols):
    return [int(a == 1 or b == 2) for a, b in zip(symbols, symbols[1:])]


def record(book, h, near):
    own = [entry.reply for entry in book[:-1]]
    signs = [tuple(map(law.field, own))]
    rows = [alignment(own)]
    recovered = 0
    for i, peer in enumerate(near[h]):
        words = stationary.arrivals(book, peer)
        j = near[peer].index(h)
        signs.append(tuple(map(law.field, words)))
        rows.append(alignment(words))
        symbols = []
        for a, b in zip(rows[0], rows[-1], strict=True):
            pair = a[i] + b[j]
            symbols.append((0, 2, 1)[pair])
        estimated = decode(symbols)
        assert estimated == [int(a != b) for a, b in
                             zip(signs[0][:-2], signs[-1][:-2], strict=True)]
        recovered += len(estimated)
    return tuple(signs), tuple(rows), recovered


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    pages, journals = sha256(), sha256()
    data = []
    for i, (level, opening) in enumerate(PANELS):
        near = neighbours(level)
        dist = distances(near, 0)
        first = 14830000 + 100*i
        counts = 0
        products, combined = set(), set()
        twins = []
        for index, code in enumerate([*range(32), 1, 31]):
            seed = first + (index if index < 32 else 40)
            books = rule.settle(level, seed, opening, code, seed%3)
            check(books, near)
            for h, log in enumerate(books):
                signs, align, n = record(log, h, near)
                counts += n
                if index < 32 and h == 16:
                    products.add(signs)
                    combined.add((signs, align))
            if index >= 32:
                twins.append(books)
            pages.update(encoded(books))
            journals.update(sha256(repr(books).encode("ascii")).digest())
        changes = [h for h, d in enumerate(dist) if d >= 3 and twins[0][h] != twins[1][h]]
        data.append(dict(first=first, level=level, opening=hex(opening), directed=counts,
                         products=len(products), combined=len(combined), changed=changes))
    return dict(panels=data, pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
