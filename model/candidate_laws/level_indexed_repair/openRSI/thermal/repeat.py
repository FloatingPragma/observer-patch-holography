"""Check the two counters, joint score identity and sharp repeat bounds."""

from fractions import Fraction as Q
from math import comb
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CYCLES = "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc"


def clocks():
    book = run_path(str(HERE / "books.py"))
    cases = book["D"]["loads"](HERE / "cycles.json.gz", CYCLES)
    openings = book["archives"]()
    assert [tuple(row[0]) for row in cases] == book["KEYS"]
    assert book["IDS"][5] == 10 and book["IDS"][6] == 3
    assert book["LINKS"][5] == (4, 8, 6) and book["IDS"][4] == 23
    read, lags = book["read"], book["lags"]
    reports = {}
    for key, a, b in cases:
        initial, command = openings[tuple(key)], key[3]
        first, _ = read(initial, a, key[0], False)
        short, issues = read(initial, b, key[0], True)
        assert reports.setdefault(command, first) == first
        paid = [
            int(i == 0 and door == 2)
            for seq in a[:1040]
            for i, door in enumerate(x for x in bytes.fromhex(seq[5]) if x < 3)
        ]
        assert paid == [1 - command, command, 0] * 483
        if not command:
            for n, word in ((20, bytes(x == 1 for x in short)), (39, issues)):
                assert lags(word) == (1,) + (0,) * (n - 1)
                assert len({word[j:] + word[:j] for j in range(n)}) == n
    for door in range(3):
        left, right = [lags(bytes(x == door for x in reports[c])) for c in (0, 1)]
        assert (left == right) == (door != 2)
        if door == 2:
            assert left[:2] == (483, 86) and right[:2] == (483, 88)


def scores(n, energies):
    levels = run_path(str(HERE / "sharp.py"))["levels"]
    d = levels(n, energies)
    assert comb(d - 1, 2) < n - 1 <= comb(d, 2)
    # Centered unit variance, then restore variance and mean of the indicator.
    p = Q(1, n)
    gram = [p * (1 - p) * Q(n * int(j == 0) - 1, n - 1) + p**2 for j in range(n)]
    assert gram == [p] + [0] * (n - 1)
    a, b = [i**2 - 7 for i in range(n)], [(-1) ** i * i for i in range(n)]
    for lag in range(n):
        assert sum(
            a[i] * b[j] * gram[(j + lag - i) % n] for i in range(n) for j in range(n)
        ) == p * sum(a[i] * b[(i - lag) % n] for i in range(n))
    return d


def floor(n, d, p, e):
    b = min(Q(1, d), p + e)
    return (n * (b**2 + (1 - b) ** 2 / (d - 1)) - 1) / (n - 1) - e


def repeat(n):
    p = Q(1, n)
    threshold = Q(1, n * (n - 2))
    assert floor(n, n, p, 0) == 0
    for d in range(2, n):
        bound = Q(n - d, n * (d - 1))
        assert floor(n, d, p, 0) == bound >= threshold
        # Upper errors in hit probability and square root of repeat failure.
        err = Q(1, 100000)
        assert floor(n, d, p + err, err) > threshold / 2
        previous = 1
        for lift in (1, 2, 3):
            energies = [0, *(i + lift * n for i in range(1, d))]
            assert len({i % n for i in energies}) == d
            g = 1 / sum(Q(1, 2**i) for i in energies)
            mean = (1 - g) / (d - 1)
            x = (p - mean) / (g - mean)
            y = (1 - x) / (d - 1)
            assert 0 < x < p < y and g * x + (1 - g) * y == p
            lower = Q(1, 1 + (d - 1) * 2 ** max(energies))
            assert lower <= g / 2 ** max(energies)
            b = (p - lower) / (1 - d * lower)
            assert x <= b < p and floor(n, d, b, 0) > bound
            # In the sum over all shifts only equal phases survive.
            loss = (n * (x**2 + (d - 1) * y**2) - 1) / (n - 1)
            assert bound < loss < previous
            previous = loss
        assert previous - bound < Q(1, 2**n)
    return threshold


def check():
    clocks()
    for n, energies in (
        (20, [0, 1, 2, 9, 19, 34, 45]),
        (39, [0, 6, 13, 49, 85, 87, 110, 138, 154, 183]),
    ):
        print(n, "dates, pair minimum", scores(n, energies), "repeat limit", repeat(n))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
