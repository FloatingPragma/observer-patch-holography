"""Run to coverage. Strip each input to the readers before checking their answers."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import bit, check, encoded, neighbours
from .. import patches, reader as angular, search, stationary
from . import reader, rule

RECORD = Path(__file__).with_name("results.json")
HOMES = (16, 78)
SOURCE = 27


def products(book):
    return tuple(bit(entry.reply) for entry in book[:-1])


def envelope(book, source):
    return next(i for i, e in enumerate(book) if source in dict(e.new))


def probe(level, arm, run):
    near = neighbours(level)
    n = len(near)
    marked = arm != "empty"
    x = (0x1F, stationary.MARKS)[level] if marked else 0
    expected = [((row & x).bit_count() % 2) for row in search.responses(near, 1)[0]]
    radius = (2, 6)[level]
    known = [{} for _ in near]
    stats = Counter()
    for sender in range(n):
        seed = 14840000 + 1000*level + 300*marked + 2*sender
        shots = [run(level, seed+t, x, sender, (t,), arm == "control") for t in (1, 2)]
        for h in range(n):
            if h == sender:
                continue
            first, second = (books[h] for books in shots)
            d = envelope(first, sender)
            assert d == envelope(second, sender)
            if d+3 >= len(first)-1:
                continue
            anchor, front, signal = reader.observe(products(first), products(second), d)
            # Omit the future sender from every inference at the two test homes.
            if not (level and sender == SOURCE and h in HOMES):
                known[h][h] = 0, anchor
                if front:
                    known[h][sender] = d, anchor ^ signal
            stats["odd" if front else "even"] += 1
            stats["nonzero"] += signal
            stats["misses"] += signal != (front & (expected[h] ^ expected[sender]))
            assert anchor == expected[h]
            assert not signal or front
            if arm == "control":
                assert not signal
    profiles = []
    if arm != "control":
        assert stats["misses"] == 0
        for obs in known:
            short = {s: v for s, (d, v) in obs.items() if d < radius}
            local = {s: v for s, (d, v) in obs.items() if d <= radius}
            stats["ambiguous_before"] += reader.candidates(near, short)[1] > 0
            k, free = reader.candidates(near, local)
            assert free == 0 and k == sum(b << i for i, b in enumerate(expected))
            profiles.append(k)
        stats["recovered"] = len(profiles)
    return dict(counts=stats, profile=hex(profiles[0]) if profiles else None), profiles


def withheld(profiles, run):
    near = neighbours(1)
    menus = {(h, control): reader.catalogue(near, profiles[h], SOURCE, h, control)
             for h in HOMES for control in (False, True)}
    counts = Counter()
    for message in range(32):
        x = stationary.MARKS
        if message & 2:
            x ^= patches.NULL
        if message & 1:
            x ^= (1 << 80) - 1
        slots = tuple(i+1 for i in range(5) if message >> i & 1)
        books = run(1, 14843000+message, x, SOURCE if slots else None, slots or (1,))
        for h in HOMES:
            own = products(books[h])
            sample = tuple(b ^ own[0] for b in own[7:12])
            for control in (False, True):
                decoded = menus[h, control][sample]
                counts[f"{h}_control" if control else str(h)] += decoded == message

    for seed in range(14843100, 14843116):
        for j, log in enumerate(run(1, seed, stationary.MARKS)):
            for i, (_, turns) in enumerate(search.reports(log)):
                label = angular.select(log[i].reply, log[i+1].received)
                for h in HOMES:
                    expected = "short" if profiles[h] >> j & 1 else "long"
                    assert expected == label
                counts[label] += 1
                counts[label+"_straight"] += turns < 2
    return counts


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    pages, journals = sha256(), sha256()
    cases = {}
    total = 0

    def run(level, *args):
        nonlocal total
        books = rule.settle(level, *args)
        check(books, neighbours(level))
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        total += 1
        return books

    for level in (0, 1):
        for arm in ("empty", "control", "marked"):
            cases[arm+str(level)], profiles = probe(level, arm, run)
    fresh = withheld(profiles, run)
    return dict(cases=cases, fresh=fresh, count=total,
                pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
