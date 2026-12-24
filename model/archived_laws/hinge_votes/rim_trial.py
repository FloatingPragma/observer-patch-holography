"""What the rim can predict about a later prefix at the centre."""

from collections import Counter
import json

import numpy as np
from flint import fmpq as Q

from ..hinge import law
from ..hinge.screen import Screen
from . import cut, journal, kernel, native_hand, prepare, rim, stock
from .interface_trial import require


def panels(s):
    """Supply the chart. The same panels are used for every release."""
    geometry = []
    for h in range(s.n_homes):
        dist = stock.distance(s, h)
        for width in (5, 6, 7):
            inside = {g for g, r in dist.items() if r <= width}
            near, visible = stock.region(s, inside)
            readers = sorted(g for g, r in dist.items() if r == width)
            geometry.append((h, width, near, visible, readers))
    return geometry


def read(waves, sparse):
    # Batch a set of independent column lookups. A column's answer
    # never depends on which other readings are submitted.
    front = [rim.read(w1, k, 4) for w1, w2 in waves for k in range(3)]
    echo = [
        rim.read(w2, k, rim.FEW if sparse else rim.PRECISE)
        for w1, w2 in waves
        for k in range(3)
    ]
    one = rim.decode(front)
    both = rim.decode(front, echo, sparse=sparse)
    return one, both


def predict(s, geometry, sparse, decoded):
    degree = stock.corners(s)
    rows = []
    for h, width, near, visible, readers in geometry:
        slots = [(g, k) for g in readers for k in range(3)]
        values = [decoded[3 * g + k] for g, k in slots]
        received = rim.pool(s, slots, values)
        known = {v: received[v] for v in visible if v in received}
        if sparse:
            # At Q=12 no fivefold site can carry a mark.
            for v in visible:
                if degree[v] == 5:
                    require(known.setdefault(v, 0) == 0)
        choices = None
        if sparse and known.keys() == visible:
            choices = stock.counts(*stock.remaining(degree, 12, known))
        rows.append((known, choices))
    return rows


def score(s, geometry, books, predictions, sparse):
    degree = stock.corners(s)
    result = Counter()
    for (h, width, near, visible, readers), (known, choices) in zip(
        geometry, predictions, strict=True
    ):
        true = {}
        for p in books[h][: width + 1]:
            stock.extend(s, p, true)
        require(true.keys() == visible)
        require(known.items() <= true.items())
        if known.keys() == visible:
            result[f"complete_{width}"] += 1
            if sparse:
                require(choices == stock.counts(*stock.remaining(degree, 12, true)) > 0)
        else:
            result[f"missed_bits_{width}"] += len(visible) - len(known)
        result["bits"] += len(known)
    return dict(sorted(result.items()))


def trial(s, geometry, op, sparse, partitions=None):
    books = journal.settle(s, op)
    waves = [(b[1].wave, b[2].wave) for b in books]
    one, both = read(waves, sparse)
    forecasts = [predict(s, geometry, sparse, d) for d in (one, both)]
    votes = rim.ballots(s, both)
    support = {g: rim.supports(s, g) for g in votes}
    for i, (_, width, _, visible, readers) in enumerate(geometry):
        if width == 5:
            require(rim.recover(readers, support, votes, visible) == forecasts[1][i][0])
    # Open the first reports only after the two forecasts have been made.
    counts = [score(s, geometry, books, p, sparse) for p in forecasts]
    if partitions is not None:
        for i, (h, width, _, visible, _) in enumerate(geometry):
            if width in (5, 6):
                known, _ = forecasts[width - 5][i]
                require(known.keys() == visible)
                marks = frozenset(v for v, b in known.items() if b)
                partitions.setdefault((h, width), []).append(
                    (marks, books[h][: width + 1])
                )
    replay, _, err = kernel.release(s, op, 3, bits=journal.BITS)
    require(err < Q(1, 2**80))
    address = {int(v): (g, j) for g, t in enumerate(s.homes) for j, v in enumerate(t)}
    for h, (w1, w2) in enumerate(waves):
        for i, group in enumerate((w1, w2), 1):
            require(
                tuple(replay[i, h].flat) == tuple(Q(v, journal.UNIT) for v in group)
            )
        for k in range(3):
            values = both[3 * h + k]
            for v, q in zip(rim.sites(s, h, k), values, strict=True):
                if q is not None:
                    # Independent reading at an incident home.
                    g, j = address[v]
                    require(q == abs(books[g][0].arrivals[0][2][4 * j]))
    return dict(sha256=cut.digest(books), one=counts[0], both=counts[1]), books


def compare(s, geometry, first, second):
    rows = []
    for h, width, near, visible, readers in geometry:
        if h != 15:
            continue

        def count(book):
            known = {}
            for p in book[: width + 1]:
                stock.extend(s, p, known)
            return stock.counts(*stock.remaining(stock.corners(s), 12, known))

        steps = [
            i
            for i in range(1, 5)
            if any(first[j][i].wave != second[j][i].wave for j in readers)
        ]
        rows.append(
            dict(
                width=width,
                first_change=steps[:1],
                choices=[count(x[h]) for x in (first, second)],
            )
        )
    return rows


def survey():
    s = Screen(2)
    geometry = panels(s)
    runs = []
    for seed in (14171100, 14171101):
        report, _ = trial(s, geometry, law.opening(s, seed), False)
        runs.append(dict(seed=seed, **report))
    pilot = 14171102
    signs = stock.signing(s, pilot)
    matched = None
    partitions = {}
    for x, y in [
        (14, 56),
        (14, 23),
        (24, 23),
        (56, 24),
        (14, 125),
        (20, 23),
        (102, 160),
        (159, 160),
    ]:
        marks = np.zeros(s.n_corners, dtype=bool)
        marks[[x, y]] = True
        op = prepare.prescribe(s, signs, marks)
        report, books = trial(s, geometry, op, True, partitions)
        runs.append(dict(pair=[x, y], **report))
        if x == 102:
            matched = books
    require(len(partitions) == 640)
    for pairs in partitions.values():
        # Equal forecast masks iff equal *whole* prefixes for this signing.
        require(
            len(set(pairs)) == len({m for m, x in pairs}) == len({x for m, x in pairs})
        )
    return dict(
        level=2,
        atlas=native_hand.ports(s)[0],
        pilot=pilot,
        runs=runs,
        matches=compare(s, geometry, matched, books),
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
