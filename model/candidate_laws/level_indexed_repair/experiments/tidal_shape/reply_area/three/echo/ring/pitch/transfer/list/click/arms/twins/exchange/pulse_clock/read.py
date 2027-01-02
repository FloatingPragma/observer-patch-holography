"""Bound two sponsor shifts at each of the 1486 marked returns."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path


def passes(f, p, q):
    """Necessary and sufficient comparisons with D = f + h = 2."""
    assert 0 < f < 2
    # At 19, intake precedes a simultaneous issue. At 8, recovery costs 4.
    if 2 + p < f or max(4, 2 + p + f + (2 - f)) != 4:
        return False
    # Once 8's issue is unchanged, 21 still pays 8 at 6.
    return 6 + q == 6


def check(folder=Path(__file__).resolve().parent.parent):
    ties = run_path(str(folder / "ties.py"))
    clocks = run_path(str(folder / "three_clocks.py"))
    probes = clocks["T"]
    pairs = {}
    for row in probes["records"]() + clocks["records"]():
        pr, s, a, c, n, bits, log, raw, u, v, bills = row
        books = ties["read"](row)
        order = probes["plan"](s, a, c, n, bits)
        words, marks, paid, costs, arrivals, issues = ties["FIT"]["forecast"](
            *row[:6], order
        )
        assert words == raw and (marks[0], marks[7]) == (u[0], v[0])
        assert sorted(log) == sorted(paid)
        for entry, word, code in bills:
            assert costs[entry] == len(bytes.fromhex(word)) and code == 8

        def window(i, start, end):
            lo = bisect_right(arrivals[i], start) + bisect_right(issues[i], start)
            hi = bisect_right(arrivals[i], end) + bisect_right(issues[i], end)
            return books[ties["U"][i]][lo:hi]

        for j, bit in enumerate(bits):
            k = 42 + 2 * s + 2 * n * j
            t = arrivals[0][k - 1] - 1  # 8 sends. Unit split for locating the entries.
            z = int(a == c and bit == "1")
            assert u[0][k - 1] == 40 + 2 * s + 2 * n * j + z
            assert t == 4 * (82 + 4 * s + (4 * n - 1) * j) - 2
            burst = (-42, -42, -8)
            assert window(0, t - 3, t + 7) == (*burst, 8, *burst, *burst)
            assert window(1, t - 1, t + 3) == (-19, 19)
            assert window(1, t - 1, t) == (-19,)
            assert window(1, t + 2, t + 3) == (19,)
            # No spare payment or pending grant at 8 between send and intake.
            r = bisect_right(arrivals[1], t)
            w = bisect_right(issues[1], t)
            assert r - w + sum(g for h, m, g in log if h == 8 and m <= r + w) == 0
            relay = window(1, t + 3, t + 4)
            assert relay in ((-21,), (-21, -3))
            assert window(3, t - 1, t + 4) == (-23, 23, -21)
            assert window(3, t + 3, t + 4) == (-21,)
            assert window(2, t - 2, t + 6) == (*((38, 8) if pr else (8, 38)), -8, -42)
            assert window(2, t + 5, t + 6) == (-8, -42)
            payers = (19, 21) if len(relay) == 1 else (3, 19, 21)
            assert window(1, t + 4, t + 7) == (payers[::-1] if pr else payers)
            # Stations at different heights. No date here is a native time.
            left = bisect_right(arrivals[3], t - 2)
            right = bisect_right(issues[3], t - 2)
            assert issues[3][right - 1] == t - 8
            assert (
                left
                - right
                + sum(g for h, m, g in log if h == 38 and m <= left + right)
                == 0
            )
            assert window(3, t - 2, t - 1) == (21,)
            assert window(3, t - 1, t) == (-23,)
            b40 = (-42, -42, -23)
            assert window(7, t - 5, t - 4) == b40
            assert window(7, t - 1, t) == b40
            payers23 = (10, 38, 40)
            assert window(4, t, t + 1) == (payers23[::-1] if pr else payers23)
            key = (s, a, c, n, bits, j)
            pair = pairs.setdefault(key, {})
            assert pr not in pair
            pair[pr] = z, len(payers)
    assert all(set(p) == {False, True} and p[False] == p[True] for p in pairs.values())
    counts = Counter(p[False] for p in pairs.values())
    assert counts == {(1, 2): 136, (1, 3): 32, (0, 2): 408, (0, 3): 96}
    for i in range(1, 16):
        f = Fraction(i, 8)
        h = 2 - f
        for p in (-2 * h, -h, -h / 2, 0, h / 2):
            for q in (-h / 2, 0, h / 2):
                assert passes(f, p, q) == (-h <= p <= 0 and q == 0)
    print("672 paired comparisons at 19, 168 bright and 504 blank. Three reversals.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
