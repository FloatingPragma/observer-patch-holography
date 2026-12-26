"""Run a free opening and intervened replicas. Score separate and combined records."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import bit, check, encoded, neighbours
from .. import patches, reader as angular
from . import reader, rule, tomography, trial

RECORD = Path(__file__).with_name("changing.json")
PAIRS = (((0, 19), (1, 18)), ((0, 78), (1, 77)))


def score(near, books, profile, counters, source=None):
    estimates = [reader.trace(near, profile, source, 21, control) for control in (False, True)]
    for h, log in enumerate(books):
        own = trial.products(log)
        for t in range(1, len(own)):
            selected = int(angular.select(log[t-1].reply, log[t].received) == "short")
            first = (profile >> h) & 1
            counters["positions"] += 1
            counters["frozen_misses"] += selected != first
            for key, rows in zip(("new", "immediate"), estimates, strict=True):
                prev = rows[t-1]
                q = first ^ prev[h] ^ (sum(prev[j] for j in near[h]) % 2)
                counters[key+"_products"] += rows[t][h] != own[t] ^ own[0]
                counters[key+"_questions"] += q != selected


def panel(level):
    start = 14850000 + 1000*level
    near = neighbours(level)
    n = len(near)
    pairs = PAIRS[level]
    homes = sorted(h for pair in pairs for h in pair)
    pages, journals = sha256(), sha256()
    total = 0

    def run(offset, launch, sender=None, slots=(1,)):
        nonlocal total
        books = rule.settle(level, start+offset, launch, sender, slots)
        check(books, near)
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        total += 1
        return books

    free = run(0, None)
    # Only the preparer sees copies of the opening words.
    x = sum(bit(word) << h for e in free[0] for h, word in e.new)
    inputs = {h: {} for h in homes}
    for s in range(n):
        for pulse in (2, 3):
            books = run(8+2*s+pulse, x, s, (pulse,))
            for h in homes:
                inputs[h][s, pulse] = trial.products(books[h])

    profiles = []
    measurements = Counter()
    for left, right in pairs:
        parts = []
        for h in (left, right):
            known, simple = tomography.local(near, h, trial.products(free[h]), inputs[h])
            parts.append(known)
            measurements["comparisons"] += len(known)-1
            measurements["omit_misses"] += sum(known[i] != simple[i] for i in known)
        measurements["filled"] += n - len(parts[0] | parts[1])
        profile = tomography.complete(near, *parts)
        assert profile is not None
        profiles.append(profile)
    assert profiles[0] == profiles[1]
    measured, held = Counter(), Counter()
    score(near, free, profiles[0], measured)
    measured["outside"] = (n-len(homes))*(len(free[0])-2)
    for i, change in enumerate([0, (1 << n)-1] + ([patches.NULL] if level else [])):
        for mode, source in enumerate((None, (7, 27)[level])):
            books = run(300 + 2*i + mode, x ^ change, source, (1, 3, 5))
            score(near, books, profiles[0], held, source)
    return dict(first=start, profile=hex(profiles[0]), local=measurements, free=measured,
                held=held, count=total, pages=pages.hexdigest(), journals=journals.hexdigest())


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    return [panel(level) for level in (0, 1)]


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
