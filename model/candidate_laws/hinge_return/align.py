"""Identify the common reply from unnumbered comparisons on three named links."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
import json

from ..hinge import law
from ..hinge.screen import Screen
from .read import back, first
from .replay import digest, execute, independent


def continuation(q, previous, u, current):
    return u + Q(2, q) * (sum(current) + sum(previous) - 3 * u)


def interpretations(triples, lane, book):
    """Key by the reading. Retain every possible placement and frame for it."""
    if (len(triples), len(book)) not in ((4, 6), (6, 7)):
        raise ValueError("Expected four triples and six receipts or six and seven")
    matches = defaultdict(list)
    for slots in combinations(range(len(book)), len(triples)):
        for sign in (-1, 1):
            values = tuple(
                x[lane] + sign * book[j] for x, j in zip(triples, slots, strict=True)
            )
            for q in (3, 4, 5):
                if all(
                    values[i]
                    == continuation(q, triples[i - 1], values[i - 1], triples[i])
                    for i in range(1, len(triples))
                ):
                    matches[q, values].append((slots, sign))
    return dict(matches)


def extend(reading, previous, current, lane, book, matches):
    """Ask for one additional earlier input. No assumption of equal spacing."""
    q, values = reading
    u = (q * values[0] - 2 * (sum(current) + sum(previous))) / (q - 6)
    return [
        (slots, sign)
        for slots, sign in matches
        if sign * (u - previous[lane]) in book[: slots[0]]
    ]


def consensus(reports):
    a, b, c = [set(report) for report in reports]
    return (a & b) | (a & c) | (b & c)


def predict(reading, previous, arrivals):
    q, values = reading
    u = values[-1]
    result = []
    for current in arrivals:
        u = continuation(q, previous, u, current)
        result.append(tuple(u - x for x in current))
        previous = current
    return tuple(result)


def decoy(triples, q, lane):
    """A synthetic report following a different legal coefficient locally."""
    other = 3 if q != 3 else 4
    u = Q(13, 7)
    values = [u]
    for i in range(1, len(triples)):
        values.append(continuation(other, triples[i - 1], values[-1], triples[i]))
    # No claim of global realizability. These words fool a single-lane check.
    words = (Q(17), Q(-13)) + tuple(
        x - t[lane] for x, t in zip(values, triples, strict=True)
    )
    return (other, tuple(values)), interpretations(triples, lane, words)


def score(s, x, h, stats, ties):
    local = x[1:5, h]
    books = tuple(zip(*(back(row, s, h) for row in x[:6]), strict=True))
    reports = [interpretations(local, i, book) for i, book in enumerate(books)]
    readings = consensus(reports)
    stats["homes"] += 1
    stats["unique"] += len(readings) == 1
    # In any two stories with at most one liar, at least one book is
    # honest in both. All single-book alternatives therefore matter.
    robust = len(set().union(*reports)) == 1

    # Only the scorer uses the launch calibration and true placement.
    q, signs = first(s, x, h)
    values = tuple(
        t[0] + signs[0] * y for t, y in zip(local, books[0][2:], strict=True)
    )
    actual = q, values
    assert actual in readings
    for i, report in enumerate(reports):
        assert ((2, 3, 4, 5), signs[i]) in report[actual]
        matches = report[actual]
        narrowed = extend(actual, x[0, h], local[0], i, books[i], matches)
        assert ((2, 3, 4, 5), signs[i]) in narrowed
        stats["ambiguous_placements"] += len({pos for pos, _ in matches}) > 1
        stats["ambiguous_signs"] += len({sgn for _, sgn in matches}) > 1
        stats["still_ambiguous"] += len(narrowed) > 1
        if len(matches) > 1:
            ties.append(f"{h}.{i}")
            if len(narrowed) > 1:
                ties.append(f"{h}.{i} after extension")
    if not robust:
        ties.append(f"{h} alternative reading")
        return
    stats["robust"] += 1
    (selected,) = readings
    predicted = predict(selected, local[-1], x[5:7, h])
    for result, row in zip(predicted, x[6:], strict=True):
        assert result == tuple(
            a * b for a, b in zip(signs, back(row, s, h), strict=True)
        )
        stats["words"] += len(result)

    fake = []
    for i in range(3):
        false, report = decoy(local, q, i)
        assert false in report and false != actual
        assert consensus(reports[:i] + [report] + reports[i + 1 :]) == {actual}
        fake.append(report)
        stats["single_replacements"] += 1
    wrong = consensus([fake[0], fake[1], reports[2]])
    assert false in wrong
    stats["false_unique_with_two"] += len(wrong) == 1


def trial(level, seed):
    s = Screen(level)
    op = law.opening(s, seed)
    x = execute(s, op)
    independent(s, op, 0, None, x)
    stats = Counter()
    ties = []
    for h in range(s.n_homes):
        score(s, x, h, stats, ties)
    return dict(sha256=digest(x), counts=dict(stats), ambiguities=ties)


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    return {
        f"{level}-{seed}": trial(level, seed)
        for level in range(3)
        for seed in (14130156, 14130157)
    }


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
