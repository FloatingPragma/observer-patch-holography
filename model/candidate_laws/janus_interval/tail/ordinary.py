"""Withhold first copies, signs, all other histories and late products."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import bit, check, encoded, neighbours
from .. import stationary
from . import changing, passive, rule

RECORD = Path(__file__).with_name("ordinary.json")


def relative(words, length):
    data = [bit(word) for word in words[:length]]
    return tuple(b ^ data[0] for b in data)


def visible(books, group, length, direct):
    histories = {}
    for h in group:
        log = books[h]
        histories[h] = relative([e.reply for e in log[:length]], length)
        if direct:
            for j, _ in log[1].received:
                report = relative(stationary.arrivals(log[:length+1], j), length)
                if histories.setdefault(j, report) != report:
                    raise ValueError("Conflicting direct reports")
    return histories


def panel(level):
    start = 14860000 + 1000*level
    length = (6, 10)[level]
    near = neighbours(level)
    pages, journals = sha256(), sha256()

    def run(seed, launch=None):
        books = rule.settle(level, seed, launch)
        check(books, near)
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        return books

    counts = Counter()
    profiles = []
    for seed in range(start, start+16):
        books = run(seed)
        recovered = []
        for direct, sides in ((False, passive.OWN[level]), (True, passive.DIRECT[level])):
            a, b = [visible(books, side, length, direct) for side in sides]
            assert not a.keys() & b.keys()
            recovered.extend(passive.expand(near, v) for v in (a, b))
        assert len(set(recovered)) == 1
        profiles.append(hex(recovered[0]))
        changing.score(near, books, recovered[0], counts)
        if level:
            counts["later"] += (len(books[0])-1-length)*len(near)
            counts["last_outside"] += len(near) - len(a.keys() | b.keys())

    reduced = passive.DIRECT[level][0][:-1]
    x, k = passive.ambiguity(near, reduced)
    left, right = [run(14862000+level, mask) for mask in (0, x)]
    assert visible(left, reduced, len(left[0])-1, True) == visible(right, reduced, len(right[0])-1, True)
    different = sum((bit(log[0].reply) ^ bit(log[1].reply)) << h for h, log in enumerate(right))
    assert different == k != 0
    return dict(first=start, counts=counts, profiles=profiles, hidden=hex(k), second=hex(x),
                pages=pages.hexdigest(), journals=journals.hexdigest())


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    return [panel(level) for level in (0, 1)]


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
