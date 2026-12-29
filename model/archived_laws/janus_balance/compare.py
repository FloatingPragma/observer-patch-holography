"""Replay both procedures. The intervening question remains in every book."""

from collections import Counter
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, echo, law


def trial(p, arm, setting):
    r = int(arm == 2)
    start = 14192000 + 32 * (3 * p + arm)

    def question(h, version):
        if version < r:
            return echo.AXIS, 1
        return law.JOINT if version == r else None

    tags = [row.tag for row in setting.outlets]
    first = Counter()
    counts = Counter()
    sha = sha256()
    for seed in range(start, start + 32):
        initial = [p] * 20
        books = law.settle(
            0, seed, initial, question, order=seed % 3, registered=setting
        )
        for h, book in enumerate(books):
            held = book[r].reply
            check(held.request == law.JOINT)
            check(dict(books[held.peer][r + 1].received)[h] == held)
            counts[held.page.q, held.page.w] += 1
            if r:
                check(book[0].reply.request == (echo.AXIS, 1))
                first[book[0].reply.page.w] += 1
        audit.independent(0, seed, initial, books, question, registered=setting)
        sha.update(bytes.fromhex(digest(books)))
    return dict(
        input=p,
        arm=arm,
        seed=start,
        count=32,
        sha256=sha.hexdigest(),
        preceding=[first[-1], first[1]],
        counts=[counts[t] for t in tags],
    )


def survey():
    original = echo.setting(echo.WORD)
    other = echo.setting((*echo.WORD, echo.AXIS))
    return dict(
        atlas=network.levels()[0][1].mesh[0]["native_sha256"],
        word=list(echo.WORD),
        axis=echo.AXIS,
        failures=echo.failures(),
        blocks=[
            trial(p, j, m)
            for p in network.ports
            for j, m in enumerate((original, other, original))
        ],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
