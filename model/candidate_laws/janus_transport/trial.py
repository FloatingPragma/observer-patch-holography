"""Compare the late detector with every opening received at home zero."""

from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from ..janus_retain.trial import report
from . import law, audit


def survey(level, arm):
    first, count, last = (14252000, 96, 10) if level else (14250000, 256, 4)
    sha = sha256()
    rows = [[[0, 0] for _ in range(1 << (last - 1))] for _ in range(2)]
    early = sha256()
    for seed in range(first, first + count):
        books = law.settle(level, seed, arm, seed % 3)
        audit.replay(level, seed, books, arm)
        sha.update(bytes.fromhex(digest(books)))
        for entry in books[0]:
            for h, opening in entry.new:
                code = 0
                for r in range(1, last):
                    page = report(books, h, r)
                    code = 2 * code + int(page.w == -1)
                    early.update(bytes([page.q, page.x + 1, page.y + 1]))
                reading = report(books, h, last)
                row = rows[h % 2][code]
                row[0] += 1
                row[1] += opening.page.x * reading.w
    check(
        all(sum(n for n, v in half) == count * (40 if level else 10) for half in rows)
    )
    return dict(
        level=level,
        arm=arm,
        first=first,
        books=count,
        atlas=network.levels()[level][1].mesh[0]["native_sha256"],
        sha256=sha.hexdigest(),
        early=early.hexdigest(),
        forward=rows[0],
        reverse=rows[1],
    )


if __name__ == "__main__":
    print(json.dumps([survey(level, arm) for level in (0, 1) for arm in law.ARMS]))
