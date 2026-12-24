"""An observer test of the two sign sectors after collinear preparation."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

from ..janus import law as janus, network
from ..janus_exchange.audit import check, digest
from . import audit, law, reader


def block(start, z, p, q, t):
    right = network.pole(p, t)
    initial = [(network.pole(right, z), right)] * 20

    def question(h, r):
        return q if not r else None

    sha = sha256()
    counts = Counter()
    for seed in range(start, start + 32):
        books = law.settle(0, seed, initial, question, order=seed % 3)
        rows = [book[0].reply for book in books]
        for h, row in enumerate(rows):
            check(row == dict(books[row.peer][1].received)[h])
            check(reader.sign(row) == z)
        counts["hits"] += sum(row.right.w == t for row in rows)
        # Each later prediction requires only the preceding local page
        # and a page received from its selected peer.
        for h, book in enumerate(books):
            for r in range(1, len(book) - 1):
                old = book[r - 1].reply.right
                predicted = reader.local(book, r, h, True)
                a = network.pole(old.q, old.w)
                b = book[r].reply
                check(reader.sign(b) == predicted)
                hit = b.right.w == network.side(a, b.right.q)
                if janus.aligned(a, b.right.q):
                    check(hit)
                    counts["aligned"] += 1
                else:
                    counts["oblique"] += 1
                    counts["oblique_hits"] += hit
        audit.independent(0, seed, initial, books, question)
        sha.update(bytes.fromhex(digest(books)))
    return dict(
        seed=start,
        count=32,
        relative=z,
        input=p,
        request=q,
        sign=t,
        sha256=sha.hexdigest(),
        **counts,
    )


def repeat():
    """Follow up the selected orientation difference on new interleaved books."""

    def question(h, r):
        return 10 if not r else None

    sha = sha256()
    counts = Counter()
    for seed in range(14188000, 14188256):
        signs = [
            Random(f"Janus orientation/{seed}/{h}").choice((-1, 1)) for h in range(20)
        ]
        initial = [(network.pole(1, t),) * 2 for t in signs]
        books = law.settle(0, seed, initial, question, order=seed % 3)
        rows = [book[0].reply for book in books]
        for h, row in enumerate(rows):
            check(row == dict(books[row.peer][1].received)[h])
            check(reader.sign(row) == 1)
            label = "plus" if signs[h] == 1 else "minus"
            counts[label] += 1
            counts[label + "_hits"] += row.right.w == signs[h]
        audit.independent(0, seed, initial, books, question)
        sha.update(bytes.fromhex(digest(books)))
    return dict(seed=14188000, count=256, sha256=sha.hexdigest(), **counts)


def survey():
    groups = []
    start = 14187000
    for z in (-1, 1):
        rows = []
        score = 0
        for p, q, coefficient in ((0, 1, 1), (0, 10, 1), (1, 10, -1)):
            for t in (-1, 1):
                row = block(start, z, p, q, t)
                rows.append(row)
                score += coefficient * (2 * row["hits"] - 640)
                start += 32
        groups.append(dict(relative=z, numerator=score, denominator=1280, runs=rows))
    return dict(
        atlas=network.levels()[0][1].mesh[0]["native_sha256"],
        groups=groups,
        repeat=repeat(),
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
