"""An echo read on one book, then a different message read at the other end."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import check, encoded, neighbours
from .. import law, stationary, transit
from ..alternate.paired import LAUNCHES
from .shift import settle

RECORD = Path(__file__).with_name("results.json")
PAIRS = ((66, 54), (65, 53))


def estimate(book):
    own = law.field(book[0].reply)
    return 4 + int(any(law.field(word) != own for _, word in book[1].received))


def detect(products):
    return next((r for r in range(4, len(products)) if products[r] != products[r%4]), None)


def signal(book):
    return tuple(int(v != law.field(book[0].reply)) for v in
                 (law.field(entry.reply) for entry in book if entry.reply))


def train(response, code):
    return tuple(sum(response[r-j] for j in range(min(r, 5)) if code >> j & 1) % 2
                 for r in range(len(response)))


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    pages, journals = sha256(), sha256()
    near = neighbours(1)
    counts = Counter()

    def run(i, **options):
        seed = (14823000 if "positions" in options else 14822000) + i
        books = settle(seed, LAUNCHES[i], order=seed%3, **options)
        check(books, near)
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        counts["runs"] += 1
        return books

    for i in range(len(LAUNCHES)):
        base = run(i)
        for h, book in enumerate(base):
            assert transit.choices(book) == ("S" if stationary.SHORT >> h & 1 else "L") * 11
        for pair in PAIRS:
            for origin, target in (pair, pair[::-1]):
                off = run(i, sender=origin)
                d = estimate(off[origin])
                assert d == estimate(off[target])
                assert not any(signal(base[target]))
                response = signal(off[target])
                assert response.index(1) == d+1
                assert base[target][:d+1] == off[target][:d+1]
                assert any(law.field(a) != law.field(b) for (_, a), (_, b) in
                           zip(base[target][d+1].received, off[target][d+1].received, strict=True))
                assert detect(signal(off[origin])) is None
                counts[f"disabled at {d}"] += 1
                for wait in (0, 2):
                    on = run(i, sender=origin, receiver=target, wait=wait)
                    received = detect(signal(on[origin]))
                    predicted = 1 + 2*d + wait
                    assert received == (predicted if predicted <= 11 else None)
                    assert on[origin][:predicted] == off[origin][:predicted]
                    if received is not None:
                        assert received - 1 - 2*estimate(on[origin]) == wait
                    counts[f"distance {d}, wait {wait}, return {received}"] += 1

                dictionary = {train(response, j): j for j in range(32)}
                assert len(dictionary) == 32
                extra = run(i, sender=origin, positions=(1, 2, 3, 4, 5))
                assert dictionary[signal(extra[target])] == 31
                counts["trains"] += 1
    return dict(counts=counts, pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
