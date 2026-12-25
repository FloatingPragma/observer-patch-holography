"""Evaluate the difficult three-way setting on complete screens."""

from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, law, menu


def block(level, p):
    near, _, end = audit.shells(level)
    count = (32, 16)[level]
    base = (14190000, 14191000)[level] + p * count
    sha = sha256()
    outcomes = Counter()
    for seed in range(base, base + count):
        start = [p] * len(near)
        books = law.settle(level, seed, start, order=seed % 3)
        # One named observer including all remote authors at coverage.
        held = {}
        for entry in books[0][: end + 1]:
            for h, record in entry.new:
                check(h not in held)
                held[h] = record
        check(len(held) == len(near))
        for h, row in held.items():
            check(
                row == books[h][0].reply and row == dict(books[row.peer][1].received)[h]
            )
            check(row.request == law.JOINT)
            item = row.page
            outcomes[item.q, item.w, item.x] += 1
        check(audit.independent(level, seed, start, books) == end)
        sha.update(bytes.fromhex(digest(books)))
    tags = [r.tag for r in menu.joint().outlets]
    counts = [[outcomes[q, w, x] for x in (-1, 1)] for q, w in tags]
    check(sum(map(sum, counts)) == count * len(near))
    return dict(
        level=level,
        input=p,
        seed=base,
        count=count,
        counts=counts,
        sha256=sha.hexdigest(),
    )


def survey():
    return dict(
        atlases=[
            network.levels()[level][1].mesh[0]["native_sha256"] for level in (0, 1)
        ],
        tags=[list(r.tag) for r in menu.joint().outlets],
        blocks=[block(level, p) for level in (0, 1) for p in network.ports],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
