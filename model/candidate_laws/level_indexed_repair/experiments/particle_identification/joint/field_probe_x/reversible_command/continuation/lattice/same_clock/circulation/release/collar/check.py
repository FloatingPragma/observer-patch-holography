"""Conditional projection versus first return of the exterior door readings."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
S = R["S"]
T, P, A, B, C, X = range(6)
N = 21
TARGET = ((7, 7, 4), (7, 13, 7), (4, 7, 7))


def verify(doors, train, test):
    assert set(train) == S["allowed"](doors) and len(train) == N
    assert len(test) == 42 and test[:N] == test[N:]
    assert set(test) == set(train)

    # Widths for the three conditional projections, using only the first tour.
    def widths(s):
        return tuple(
            sum(t[:j] + t[j + 1 :] == s[:j] + s[j + 1 :] for t in train)
            for j in range(3)
        )

    all_out = tuple(doors[i].index(X) for i in (A, B, C))
    inward = (doors[A].index(B), *all_out[1:])
    assert widths(all_out) == (3, 3, 3) and widths(inward) == (3, 2, 3)

    # Sort B's answers by destination, preserving A and C's numbered doors.
    def answer(t):
        return (A, X, C).index(doors[B][t[1]])

    grouped = Counter(answer(s) for s in train)
    assert grouped == {0: 6, 1: 9, 2: 6}
    conditional = Counter()
    for s in train:
        group = [t for t in train if t[::2] == s[::2]]
        for t in group:
            conditional[answer(s), answer(t)] += F(1, len(group))
    for i, j in product(range(3), repeat=2):
        assert conditional[i, j] == conditional[j, i]
        assert conditional[i, j] / grouped[i] == F(TARGET[i][j], (18, 27, 18)[i])
    assert sum(conditional[i, i] for i in range(3)) == 9

    measured = Counter()
    for j, s in enumerate(test[:N]):
        t = next(t for t in test[j + 1 :] if t[::2] == s[::2])
        measured[answer(s), answer(t)] += 1
    assert sum(measured[i, i] for i in range(3)) == measured[1, 1] == 1
    assert Counter(j for (_, j), n in measured.items() for _ in range(n)) == grouped
    # Check the predicted eigenvectors and the actual normalized lag products.
    for f, rate, got in (
        ((-1, 0, 1), F(1, 6), -F(1, 3)),
        ((3, -4, 3), F(5, 54), -F(5, 9)),
    ):
        assert sum(grouped[i] * x for i, x in enumerate(f)) == 0
        for i, x in enumerate(f):
            assert (
                sum(conditional[i, j] * y for j, y in enumerate(f))
                == rate * x * grouped[i]
            )
        numerator = sum(n * f[i] * f[j] for (i, j), n in measured.items())
        assert numerator == got * sum(grouped[i] * x * x for i, x in enumerate(f))


def four():
    """Keep the same question on B in the independent four-reader aperture."""
    root = R["SOURCE"].parents[2]
    reader = run_path(str(root / "experiments/tidal_shape/reply_area/four/read.py"))
    raw = gzip.decompress((reader["HERE"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    runs = Counter()
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        attach, doors, books, n, overlaps = reader["replay"](row)
        assert not overlaps
        states = reader["trips"](doors, books, n)[81:191]
        assert len(set(states[:55])) == 55 and states[:55] == states[55:]
        assert all(None not in s for s in states)
        outside = [s[:1] + s[2:] for s in states]
        sizes = Counter(outside[:55])
        assert len(sizes) == 24 and Counter(sizes.values()) == {1: 3, 2: 11, 3: 10}
        assert (
            sum(
                states[outside.index(outside[i], i + 1)] == s
                for i, s in enumerate(states[:55])
            )
            == 3
        )
        runs[attach] += 1
    assert runs == {0: 6, 2: 6}
    print("Four readers, 12 releases. B repeats 3/55, conditional redraw 24/55.")


def main():
    orders = 0
    for a, b, c in product(
        permutations([P, B, X]), permutations([A, C, X]), set(permutations([B, X, X]))
    ):
        doors = [None, None, a, b, c]
        s = min(S["allowed"](doors))
        series = []
        for _ in range(63):
            series.append(s)
            s, _ = S["trial"](doors, s, A)
        verify(doors, series[:N], series[N:])
        orders += 1
    assert orders == 108
    raw = gzip.decompress((R["SOURCE"] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == S["DIGEST"]
    counts = Counter()
    for row in json.loads(raw):
        if row["funds"] == [600, 0]:
            doors, books = S["replay"](row)
            series = [s for s, _ in S["labels"](doors, books)]
            # Use prior issues only. All readers have issued before the first cut.
            verify(doors, series[24:45], series[45:87])
            counts[row["sites"][A]] += 1
    assert counts == {7: 4, 3: 4, 76: 4}
    print("108 orders and 12 releases. B repeats 1/21, conditional redraw 9/21.")
    print("At the first return: -1/3, -5/9. Conditional redraw: 1/6, 5/54.")
    four()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
