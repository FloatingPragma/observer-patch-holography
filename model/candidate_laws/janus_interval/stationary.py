"""Read the same deliveries at two angular resolutions on a stationary profile."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ..janus_carry.trial import check, encoded, neighbours
from . import law, reader, transit, trial

FIRST, COUNT = 14810000, 16
MARKS = 0xEEEEE
SHORT = 0x50305035FFFFF
RECORD = Path(__file__).with_name("stationary.json")


def arrivals(book, author):
    return [dict(entry.received)[author] for entry in book[1:]]


def endpoints(messages):
    for previous, word in zip(messages, messages[1:]):
        yield reader.observe(previous, word)


def turns(messages):
    p = law.signed(messages[0][-1])
    for word in messages[1:]:
        for page in word[:2]:
            r = law.signed(page)
            yield reader.angle(p, r)
            p = r
        assert p == law.signed(word[-1])


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    pages, journals = sha256(), sha256()
    data = {}
    for arm, mask in (("empty", 0), ("marked", MARKS)):
        groups = {name: dict(end=Counter(), path=Counter()) for name in ("inside", "outside")}
        for seed in range(FIRST, FIRST + COUNT):
            books = law.settle(1, seed, order=seed % 3, launch=mask)
            check(books, near)
            trial.verify_field(books, near, mask)
            marks = arrivals(books[1], 20)
            assert len(marks) == 12 and marks == arrivals(books[28], 20)
            for i, (left, _, right) in enumerate(near):
                inside = (SHORT >> i) & 1
                expected = "S" if inside and mask else "L"
                assert transit.choices(books[i]) == expected * 11
                group = groups["inside" if inside else "outside"]
                group["end"].update(endpoints(arrivals(books[left], i)))
                group["path"].update(turns(arrivals(books[right], i)))
            pages.update(encoded(books))
            journals.update(sha256(repr(books).encode("ascii")).digest())
        data[arm] = groups
    return dict(first=FIRST, count=COUNT, groups=data,
                pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
