"""Bounds for a reader of rounded words, with up to one faulty neighbour."""

from fractions import Fraction as Q
from itertools import combinations
import json
from math import lcm
from statistics import median

from ..hinge import law
from ..hinge.screen import Screen
from .read import back
from .replay import digest, execute


def residual(q, x, y, x_next, y_next, i):
    return (6 - q) * (x[i] + y) + q * (x_next[i] + y_next) - 2 * (sum(x) + sum(x_next))


def weight(q):
    return 12 + q + abs(4 - q)


def scores(triples, lane, book):
    """Integer implementation on one common denominator per report."""
    scale = lcm(
        *(v.denominator for x in triples for v in x), *(v.denominator for v in book)
    )
    x = [[int(v * scale) for v in row] for row in triples]
    y = [int(v * scale) for v in book]
    for q in (3, 4, 5):
        for slots in combinations(range(6), 4):
            for sign in (-1, 1):
                worst = max(
                    abs(residual(q, x[t], sign * y[j], x[t + 1], sign * y[k], lane))
                    for t, (j, k) in enumerate(zip(slots[:-1], slots[1:], strict=True))
                )
                yield Q(worst, scale * weight(q)), q, slots, sign


def rounded(row):
    return [Q(round(v * 512), 512) for v in row]


def recover(reports):
    """One vote per neighbour per count, even if several placements survive."""
    counts = [q for q in (3, 4, 5) if sum(q in r for r in reports) >= 2]
    if len(reports) != 3 or len(counts) != 1:
        raise ValueError("No unique count supported by two of three books")
    q = counts[0]
    rows = (r.get(q, (Q(0),) * 4) for r in reports)
    return q, tuple(median(col) for col in zip(*rows, strict=True))


def certificate(book, screen):
    margin = None
    nearest = None
    checked = 0
    for h in range(screen.n_homes):
        triples = book[1:5, h]
        observed = list(map(rounded, triples))
        votes = []
        targets = set()
        reports = zip(*(back(row, screen, h) for row in book[:6]), strict=True)
        for i, words in enumerate(reports):
            exact = set()
            for score, q, slots, sign in scores(triples, i, words):
                if not score:
                    exact.add((q, tuple(sign * words[j] for j in slots)))
                elif margin is None or score < margin:
                    margin = score
                    nearest = dict(
                        home=h, lane=i, count=q, slots=list(slots), sign=sign
                    )
            assert len(exact) == 1
            q, reply = exact.pop()
            assert q == 6 - abs(words[0])
            assert reply == tuple(v * (1 if words[0] > 0 else -1) for v in words[2:])
            targets.add(
                (q, tuple(x[i] + v for x, v in zip(triples, reply, strict=True)))
            )
            receipts = rounded(words)
            possible = {}
            for error, count, slots, sign in scores(observed, i, receipts):
                if error <= Q(1, 1024):
                    possible[count] = tuple(
                        x[i] + sign * receipts[j]
                        for x, j in zip(observed, slots, strict=True)
                    )
            assert set(possible) == {q}
            votes.append(possible)
            checked += 1
        ((q, actual),) = targets
        # A bad report can endorse the true count with arbitrary values
        # as well as a competing count. Test both extremes of the median.
        for i in range(3):
            for extreme in (-1000, 1000):
                bad = {k: (Q(extreme),) * 4 for k in (3, 4, 5)}
                selected, estimate = recover(votes[:i] + [bad] + votes[i + 1 :])
                assert selected == q
                assert all(
                    abs(a - b) <= Q(1, 512)
                    for a, b in zip(actual, estimate, strict=True)
                )
    return dict(
        sha256=digest(book),
        rounded_books=checked,
        strict_error_limit=str(margin / 2),
        nearest=nearest,
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    result = {}
    for level in range(3):
        s = Screen(level)
        for seed in (14130156, 14130157):
            book = execute(s, law.opening(s, seed))
            result[f"{level}-{seed}"] = certificate(book, s)
    return result


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
