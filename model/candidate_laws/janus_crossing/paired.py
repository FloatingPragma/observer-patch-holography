"""Paired first directions and independently held out home records."""

from collections import Counter
from functools import cache
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ..janus_carry.reader import reduce_row
from . import clock, field, reader, trial

RECORD = Path(__file__).with_name("paired.json")
N = 80
ALL = (1 << N) - 1
BANKS = (clock.CENTRES, clock.CENTRES ^ 8)
ORDER = tuple((19 * j + 2) % N for j in range(N))
GROUPS = (ORDER[:27], ORDER[27:54], ORDER[54:])


def bits(homes):
    return sum(1 << h for h in homes)


def pack(rows):
    """Bit h + 80*t holds home h in post-launch word t+1."""
    return sum(v << (N * t) for t, v in enumerate(rows))


def contrast(x, y):
    signs = field.SIDES[x, y].prod(axis=-1)
    return int.from_bytes(
        np.packbits((signs < 0).T, bitorder="little").tobytes(), "little"
    )


def observe(books):
    x = field.directions(books, 0, "x")
    y = field.directions(books, 1, "x")
    return contrast(x, y), contrast(x, np.roll(y, 1, axis=-1))


def challenges():
    bases = [
        bits(s)
        for s in [
            (0, 29),
            (3, 79),
            (0, 1, 2),
            (9, 21, 50),
            range(0, N, 2),
            range(40),
            range(0, N, 5),
            [i for i in range(N) if i.bit_count() % 2],
        ]
    ]
    for d in BANKS:
        yield d, 0
    for d in BANKS:
        for a in bases:
            for change in (0, ALL, d, d ^ ALL):
                yield d, a ^ change
    for a in bases[:4]:
        yield clock.CENTRES ^ 128, a


@cache
def response(d, a, opening=0):
    """Paired contrast, first products and differences across all ten words."""
    near = trial.neighbours(1)
    delta = (d,) + reader.free(near, opening, d, 10)
    signal = reader.forecast(near, opening, a, d, 10)
    trace = list(delta[1:])
    for h, adj in enumerate(near):
        for j, k in combinations(adj, 2):
            for r in range(10):
                for s in range(10 - r):
                    u, v = signal[r], delta[s]
                    term = ((u >> j) & (v >> k)) ^ ((u >> k) & (v >> j))
                    trace[r + s] ^= (term & 1) << h
    return pack(trace), pack(signal[1:]), pack(delta[1:])


def span(columns):
    pivots = {}
    for i, column in enumerate(columns):
        key, value = reduce_row(pivots, column, 1 << i)
        if key:
            pivots[key.bit_length() - 1] = key, value
    return pivots


def window(group, begin, end):
    return pack([bits(group)] * (end - begin + 1)) << (N * (begin - 1))


@cache
def chart(group, d):
    exposed = window(group, 1, 7)
    offset = response(d, 0)[0] & exposed
    # Delete one central and one outer address, fixing the two free choices.
    columns = [
        (response(d, 1 << h)[0] & exposed) ^ offset for h in range(N) if h not in (0, 7)
    ]
    pivots = span(columns)
    if len(pivots) != 78:
        raise ValueError("Insufficient independent readings")
    return offset, pivots


def read(group, early):
    """Return a 79-bit report or reject. Only exposed bits are accepted."""
    if early & ~window(group, 1, 7):
        raise ValueError("Outside assigned readings")
    matches = []
    for i, d in enumerate(BANKS):
        offset, rows = chart(group, d)
        residue, x = reduce_row(rows, early ^ offset, 0)
        if not residue:
            matches.append((x << 1) | i)
    if len(matches) > 1:
        raise ValueError("Unseparated alternatives")
    return matches[0] if matches else None


def alternatives(report):
    if not 0 <= report < 1 << 79:
        raise ValueError("Outside report alphabet")
    d = BANKS[report & 1]
    direct = [h for h in range(N) if h not in (0, 7)]
    a = bits(h for i, h in enumerate(direct) if report >> (i + 1) & 1)
    return d, (a, a ^ ALL, a ^ d, a ^ ALL ^ d)


def anchors(group):
    return tuple(
        next(h for h in group if h > 3 and (h % 4 == 3) == centre)
        for centre in (True, False)
    )


def resolve(report, observed):
    d, choices = alternatives(report)
    return tuple(
        a
        for a in choices
        if all(response(d, a)[1] >> h & 1 == v for h, v in observed.items())
    )


def score(books):
    """Read disjoint groups before accessing the held-out products."""
    measured, cycled = observe(books)
    reports = [read(g, measured & window(g, 1, 7)) for g in GROUPS]
    rotated = [read(g, cycled & window(g, 1, 7)) for g in GROUPS]
    _, first, second = trial.signals(books)
    a = first[0]
    d = a ^ second[0]
    actual = pack(first[1:])
    other = pack(second[1:])
    stats = Counter(
        releases=1,
        reports=3,
        rejected=reports.count(None),
        cycled_rejected=rotated.count(None),
    )
    if d not in BANKS:
        return stats
    stats["unanimous"] += int(None not in reports and len(set(reports)) == 1)
    stats["full_misses"] += (measured ^ response(d, a)[0]).bit_count()
    for i, (group, report) in enumerate(zip(GROUPS, reports, strict=True)):
        if report is None:
            continue
        choice, fits = alternatives(report)
        stats["covers"] += int(choice == d and a in fits)
        if a.bit_count() == 1:
            stats["unique_single"] += int(
                choice == d and [x for x in fits if x.bit_count() == 1] == [a]
            )
        prediction, _, delta = response(choice, fits[0])
        target = window(GROUPS[(i + 1) % 3], 8, 10)
        stats["targets"] += target.bit_count()
        stats["contrast_misses"] += ((measured ^ prediction) & target).bit_count()
        diff = actual ^ other
        changed = (diff ^ (diff << N)) & target
        stats["changes"] += changed.bit_count()
        stats["counter_misses"] += (
            (changed ^ delta ^ (delta << N)) & target
        ).bit_count()
        extra = {h: actual >> h & 1 for h in anchors(group)}
        for h, v in extra.items():
            one = resolve(report, {h: v})
            stats["two_left"] += int(len(one) == 2 and a in one)
        result = resolve(report, extra)
        stats["complete"] += int(result == (a,) and d == choice)
        if len(result) == 1:
            _, predicted, _ = response(choice, result[0])
            stats["product_targets"] += 2 * target.bit_count()
            stats["product_misses"] += ((predicted ^ actual) & target).bit_count() + (
                (predicted ^ delta ^ other) & target
            ).bit_count()
    return stats


def run():
    batch = trial.Batch(1, 14622000)
    totals = {k: Counter() for k in ("blanks", "multiple", "outside")}
    prior = None
    for i, (d, a) in enumerate(challenges()):
        books = batch.book(opening=0, launch=(a, a ^ d))
        group = totals["blanks" if i < 2 else "multiple" if d in BANKS else "outside"]
        group.update(score(books))
        if group is totals["multiple"]:
            reading, _ = observe(books)
            if (i - 2) % 4 == 0:
                prior = reading
            else:
                group["matching_variants"] += int(reading == prior)
    return batch.receipt(totals)


if __name__ == "__main__":
    RECORD.write_text(json.dumps(run(), indent=2) + "\n", encoding="utf-8")
