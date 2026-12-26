"""Paired releases with identical passive clocks. Only the audit uses the twin."""

from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import check, encoded, neighbours
from .. import law, stationary, transit
from . import alternate

SEED = 14820000
RECORD = Path(__file__).with_name("paired.json")
LAUNCHES = (
    0xEEEEE, 0x5030503511111, 0x9009A9C9A9CAEEEEE, 0x9009F9F9F9FF11111,
    0xFFF6FF606060600EEEEE, 0xFFF6FF65636563511111,
    0xFFFFFFFAFCFAFCAEEEEE, 0xFFFFFFFFFFFFFFF11111,
)
ENDS = {67: 65, 33: 53}


def disagree(opening, received, peer):
    return int(law.field(opening) != law.field(dict(received)[peer]))


def reading(book):
    base = law.field(book[0].reply)
    return next((r for r, entry in enumerate(book)
                 if entry.reply and law.field(entry.reply) != base), None)


def collect(skip):
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    run = alternate.settle if skip else law.settle
    near = neighbours(1)
    pages, journals = sha256(), sha256()
    data = []
    reference = None

    def settle(launch, pulse=None):
        books = run(1, SEED, order=SEED % 3, launch=launch, pulse=pulse)
        check(books, near)
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        return books

    for launch in LAUNCHES:
        quiet = settle(launch)
        assert [stationary.arrivals(quiet[h], 20) for h in (1, 28)] == [
            [e.reply for e in quiet[20][:-1]]
        ] * 2
        for h, log in enumerate(quiet):
            assert transit.choices(log) == ("S" if stationary.SHORT >> h & 1 else "L") * 11
        directions = [transit.directions(log) for log in quiet]
        if reference is None:
            reference = directions
        assert directions == reference

        arrivals = []
        for source, target in ((67, 33), (33, 67)):
            active = settle(launch, source)
            bits = [disagree(active[h][0].reply, active[h][1].received, ENDS[h])
                    for h in (source, target)]
            assert bits[0] == bits[1]
            predicted = 7 + 2 * bits[0] if skip else 7
            before, after = quiet[target], active[target]
            assert reading(before) is None
            first = reading(after)
            assert first == predicted
            assert before[:first] == after[:first]
            assert any(law.field(x) != law.field(y) for (_, x), (_, y) in
                       zip(before[first].received, after[first].received, strict=True))
            arrivals.append(first)
        data.append(arrivals)
    return dict(seed=SEED, count=3*len(LAUNCHES), arrivals=data,
                pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps({arm: collect(arm == "alternate") for arm in ("plain", "alternate")}, indent=2))
