"""An erasure of a whole sharp setting, with independent books for the checks."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, law, menu

BATCHES = ((0, 4, 8, 2), (3, 7, 11, 1))
REQUESTS = tuple((q, 1) for q in menu.AXES) + (law.JOINT,)


def report(book):
    held = {}
    for entry in book:
        for author, reply in entry.new:
            check(author not in held)
            held[author] = reply
    check(sorted(held) == list(range(20)))
    return held


def block(batch, setting, high=False):
    request = REQUESTS[setting]

    def first(h, r):
        return request if r == 0 else None

    start = (14195000 if high else 14194000) + 64 * (7 * batch + setting)
    counts = Counter()
    sha = sha256()
    for seed in range(start, start + 64):
        prepared = (
            list(BATCHES[batch]) + [BATCHES[batch][0]] * 16
            if high
            else list(BATCHES[batch]) * 5
        )
        Random(f"Erasure preparation/{seed}").shuffle(prepared)
        books = law.settle(0, seed, prepared, first, order=seed % 3)
        seen = report(books[0])
        check(seen == report(books[13]))
        for record in seen.values():
            check(record.request == request)
            counts[record.page.q, record.page.w] += 1
        audit.independent(0, seed, prepared, books, first)
        sha.update(bytes.fromhex(digest(books)))
    tags = [r.tag for r in law.instrument(request).outlets]
    check(sum(counts[t] for t in tags) == 1280)
    return dict(
        batch=batch,
        request=list(request),
        seed=start,
        books=64,
        counts=[counts[t] for t in tags],
        sha256=sha.hexdigest(),
    )


def survey(high=False):
    return dict(
        atlas=network.levels()[0][1].mesh[0]["native_sha256"],
        blocks=[block(b, i, high) for b in range(2) for i in range(7)],
    )


if __name__ == "__main__":
    print(json.dumps([survey(), survey(True)], indent=2))
