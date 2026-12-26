"""Full releases, arrival checks and observer scoring for Janus Interval."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ..janus_carry.trial import check, encoded, neighbours
from . import law, reader

RECORD = Path(__file__).with_name("results.json")
ARMS = ("free", "control", "empty", "source")


def bookings(level, arm):
    fixed = arm in ("empty", "source")
    return 14800000 + 1000*level + 2000*fixed, (128, 32)[level] >> fixed


def verify_field(books, near, launch):
    def bit(word):
        return sum(p.x == -1 for p in word) % 2

    now = [bit(log[0].reply) for log in books]
    if launch is not None:
        assert now == [launch >> h & 1 for h in range(len(books))]
    prior = now
    for t in range(1, len(books[0])-1):
        next_bits = [
            (prior[h]+now[h]+sum(now[j] for j in adjacent)) % 2
            for h, adjacent in enumerate(near)
        ]
        assert next_bits == [bit(log[t].reply) for log in books]
        prior, now = now, next_bits


def markers(books, level):
    sender, left, right = ((3, 1, 10), (0, 3, 4))[level]
    rows = {}
    packets = []
    for h in (left, right):
        events = [dict(entry.received)[sender] for entry in books[h][1:]]
        packets.append(events)
        rows[str(h)] = "".join(
            "S" if reader.select(prior.reply, now.received) == "short" else "L"
            for prior, now in zip(books[h], books[h][1:]) if now.reply
        )
    assert packets[0] == packets[1] == [entry.reply for entry in books[sender][:-1]]
    return rows


def release(level, arm):
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    first, count = bookings(level, arm)
    launch = dict(empty=0, source=1).get(arm)
    near = neighbours(level)
    pages, journals = sha256(), sha256()
    scores = {"long": Counter(), "short": Counter()}
    shared = None
    for seed in range(first, first+count):
        books = law.settle(level, seed, order=seed % 3, launch=launch, control=arm == "control")
        check(books, near)
        verify_field(books, near, launch)
        if seed == first and arm == "source":
            for order in range(3):
                if order != seed % 3:
                    assert books == law.settle(level, seed, order=order, launch=launch)
        if launch is not None:
            current = markers(books, level)
            assert shared is None or current == shared
            shared = current
        for book in books:
            for k, counter in reader.count(book).items():
                scores[k].update(counter)
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
    return dict(first=first, count=count, scores=scores, shared=shared,
                pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps([{a: release(l, a) for a in ARMS} for l in (0, 1)], indent=2))
