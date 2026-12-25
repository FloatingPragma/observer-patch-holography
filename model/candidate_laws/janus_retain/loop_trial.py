"""An order comparison made at the service peers of 80 authors."""

from functools import lru_cache
from hashlib import sha256
import json

from ..janus import network
from ..janus_balance import audit, menu, law as balance
from ..janus_balance.exact import Q
from ..janus_exchange.audit import check, digest
from . import law, loops, trial
from .audit import from_contrasts

FORWARD = loops.SHORT
REVERSE = FORWARD[::-1]


def settle(seed, order):
    retained = {}

    def instrument(h, r, old, heard):
        if r == 0:
            return (1, 1), None
        if r > 7:
            return None, None
        page = old.page
        tag = network.pole(page.q, page.w)
        state = law.axis(tag) if r == 1 else law.update(retained[h], page.q, page.w)
        retained[h] = state
        word = REVERSE if h % 2 else FORWARD
        if r == 7:
            return law.question(tag, state, 0, Q(1))
        return law.question(tag, state, word[r - 1], law.G)

    return balance.run(1, seed, law.opening(1, seed), instrument, order)


@lru_cache(maxsize=1024)
def projected(start, path, q, weak):
    # Independent calculation. Use homogeneous products on the delivered prefix,
    # then matrix elements in the native Gram table to reconstruct the switch.
    e = path[-1] if path else start
    weight, y = loops.transform(start, path)

    def dot(i):
        j = menu.AXES.index(min(i, network.opp[i]))
        return network.side(i, menu.AXES[j]) * y[j] / weight

    return from_contrasts(e, q, weak, dot)


def replay(seed, books):
    def instrument(h, r, book):
        if r == 0:
            return (1, 1), None
        if r > 7:
            return None, None

        def pole(x):
            return x.q if x.w == 1 else network.opp[x.q]

        start = pole(book[0].reply.page)
        path = tuple(pole(e.reply.page) for e in book[1:r])
        i = 0 if r == 7 else FORWARD[6 - r if h % 2 else r - 1]
        return projected(start, path, i, r < 7)

    check(
        audit.independent(1, seed, law.opening(1, seed), books, protocol=instrument)
        == 11
    )


def survey(first=14228000, count=512):
    tables = [[[0, 0] for _ in range(64)] for _ in range(2)]
    sha = sha256()
    for seed in range(first, first + count):
        books = settle(seed, seed % 3)
        replay(seed, books)
        sha.update(bytes.fromhex(digest(books)))
        for entry in books[0]:
            for h, opening in entry.new:
                code = 0
                for r in range(1, 7):
                    code = 2 * code + int(trial.report(books, h, r).w < 0)
                final = trial.report(books, h, 7)
                check(opening.page.q == 1 and final.q == 0)
                row = tables[h % 2][code]
                row[0] += 1
                row[1] += opening.page.w * final.w
    check(all(sum(n for n, v in arm) == 40 * count for arm in tables))
    return dict(
        first=first,
        books=count,
        sha256=sha.hexdigest(),
        atlas=network.levels()[1][1].mesh[0]["native_sha256"],
        forward=tables[0],
        reverse=tables[1],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
