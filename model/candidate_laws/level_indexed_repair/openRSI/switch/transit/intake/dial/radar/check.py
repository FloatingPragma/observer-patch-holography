"""Exact pulse comparisons on the bounded Level 202 records."""

from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "c7943e2501079c2c4a138bc467fcb7e71612a0657afb5fef8d501ff8de4067f2"
HOMES = ("131", "170", "135")
PAYERS = (170, 135, 170)


def brackets(s, u, v, source=None):
    """Remote pulse ordinals before and after each local pulse. None means missing."""
    local, other = s[HOMES[u]], s[HOMES[v]]
    if source is None:
        source = PAYERS[u]
    events = [(i, r) for i, r in enumerate(other, 1) if r[0] == PAYERS[v]]
    remote = [i for i, _ in events]
    reports = [r[u + 1] for _, r in events]
    low, high = [], []
    for i, r in enumerate(local, 1):
        if source and r[0] != source:
            continue
        low.append(bisect_right(remote, r[v + 1]) or None)
        j = bisect_left(reports, i)
        high.append(j + 1 if j < len(events) else None)
    return low, high


def band(past, h):
    # Pulse i (zero-based here) has date b+s*i in remote periods.
    lo, hi = F(0), None
    for i, d in enumerate(past):
        if d is None:
            continue
        for j, e in enumerate(h):
            if e is None:
                continue
            if i == j:
                if d >= e:
                    return F(1), F(0)
            elif i > j:
                if (d - e) * lo.denominator > lo.numerator * (i - j):
                    lo = F(d - e, i - j)
            elif hi is None or (d - e) * hi.denominator > hi.numerator * (i - j):
                hi = F(d - e, i - j)
    assert hi is not None
    return lo, hi


def combine(cases):
    low, high = {}, {}
    for past, h in cases:
        for i, (a, b) in enumerate(zip(past, h, strict=True)):
            if a is not None:
                low[i] = max(low.get(i, a), a)
            if b is not None:
                high[i] = min(high.get(i, b), b)
    n = 1 + max(*low, *high)
    return [low.get(i) for i in range(n)], [high.get(i) for i in range(n)]


def radar(s, comparison):
    h, k, length = comparison
    a, b = s["131"], s["170"]
    pulses = [j for j, r in enumerate(b, 1) if r[0] == 135]

    def stamp(i):
        # Lifetime numbers 23 (131) and 16 (170) at the cut.
        low = a[i - 24][2]
        high = next(j for j, r in enumerate(b, 1) if r[1] >= i - 23)
        return bisect_right(pulses, low), bisect_right(pulses, high)

    assert [stamp(j) for j in (24, 28, 29)] == [(0, 0), (2, 2), (2, 3)]

    def elapsed(i, j):
        return sum(stamp(j)) - sum(stamp(i))

    return elapsed(54, h), elapsed(57, k), length


def arrows(u, v, past, h):
    for i, (a, b) in enumerate(zip(past, h, strict=True), 1):
        if a:
            yield v, a, u, i
        if b:
            yield u, i, v, b


def worst(edges, step, first, third, den):
    def time(u, i):
        return (first, den, third)[u] + (i - 1) * (step, den, step)[u]

    return tuple(
        F(max(time(u, i) - time(v, j) for u, i, v, j in edges if {u, v} == pair), den)
        for pair in ({0, 1}, {0, 2}, {1, 2})
    )


def rigidity(edges, x, y, p, q):
    # C2 < B3, Bp < Cx and Cy < Bq. Eliminate one unknown slope.
    assert {(2, 2, 1, 3), (1, p, 2, x), (2, y, 1, q)} <= edges
    return F((p - 3) * (y - x) - (q - p) * (x - 2), 4 * (y - 2))


def flight_control():
    # A and B are regular. Only C has a phase error, at most 1/12.
    pulse = [(2, 1), (3, 2), (8, 6)]
    delays = []
    for j, i in pulse:
        a = F(61 + 30 * (i - 1), 26)
        next_c = F(25 + 15 * i, 13) - F(1, 12)
        assert j < a < min(j + 1, next_c)
        assert a - F(15, 13) < j
        for issue in (a - F(1, 26), j + F(1, 26)):
            assert j < issue < a
        delays.append(a - j)
    assert delays == [F(x, 26) for x in (9, 13, 3)]
    assert delays[1] - delays[2] == 5 - 4 * F(15, 13)


def check():
    flight_control()
    raw = decompress((HERE / "pulses.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    books = json.loads(raw)
    assert {k: len(batch) for k, batch in books.items()} == {
        "2": 198,
        "3": 660,
        "4": 1485,
        "0": 24,
    }
    edges = set()
    for size in ("2", "3", "4", "0"):
        ordinary = size != "0"
        counts = Counter()
        tested = []
        successes = set()
        for key, (s, comparison) in books[size].items():
            past, h = brackets(s, 0, 1)
            tested.append((past, h))
            lo, hi = band(past, h)
            if lo < hi:
                successes.add(key)
            current = set(arrows(0, 1, past, h))
            for u, v in ((0, 2), (1, 2)):
                current.update(arrows(u, v, *brackets(s, u, v)))
            edges.update(current)
            if not ordinary:
                assert past[14:16] == [18, 19]
                assert h[14] in (19, 20) and h[15] in (20, None)
                counts["no20"] += h[15] is None
                counts["long"] += {
                    (2, 2, 1, 3),
                    (1, 41, 2, 35),
                    (2, 52, 1, 59),
                } <= current
                continue
            assert lo < F(15, 13) < hi
            assert (past[0], past[1], past[5]) == (2, 3, 8)
            assert {(2, 1, 1, 2), (2, 2, 1, 3), (2, 6, 1, 8)} <= current
            for src in (0, 96, 168):
                l0, h0 = band(*brackets(s, 0, 1, src))
                counts[src] += l0 < h0
            first, second, n = radar(s, comparison)
            # At 170's 44th receipt, has 131's 57th been heard?
            bit = s["170"][44 - 17][1] >= 57 - 23
            assert second == 1 + bit and n - second in (0, 1)
            counts["second"] += second == n
            counts["three"] += {(2, 2, 1, 3), (1, 17, 2, 14), (2, 15, 1, 18)} <= current
            if size == "2":
                # The first close at 170 is 42 exactly on the 135 arrivals
                # checked by the two-reader matcher in rebuild.py.
                p = 42 if s["170"][42 - 17][0] == 135 else 43
                counts["first"] += first == 44 - p
                counts["both"] += first == 44 - p and second == n
        print(size, len(successes), counts)
        if ordinary:
            assert counts["second"] == {"2": 117, "3": 301, "4": 529}[size]
            if size == "2":
                assert (counts["first"], counts["both"]) == (171, 110)
            ll, hh = combine(tested)
            assert band(ll, hh) == (F(8, 7), F(6, 5))
            assert (ll[11], hh[4], ll[0], hh[10]) == (15, 7, 2, 14)
            assert len(successes) == len(tested)
            assert [counts[i] for i in (0, 96, 168)] == {
                "2": [2, 32, 14],
                "3": [14, 162, 80],
                "4": [65, 419, 249],
            }[size]
        else:
            assert counts["no20"] == 3 and counts["long"] == 3
            assert successes == {"A/1", "B/1", "C/1", "B/2"}
        if size == "4":
            assert counts["three"] == 12
            assert rigidity(edges, 14, 15, 17, 18) == F(1, 26)
            assert worst(edges, 15, 29, 25, 13) == (F(1, 13), -F(4, 13), F(1, 13))
            assert worst(edges, 30, 61, 50, 26) == (-F(1, 26), -F(11, 26), F(1, 13))
    assert rigidity(edges, 35, 52, 41, 59) == F(13, 50)
    assert worst(edges, 28, 75, 60, 25) == (F(13, 25), -F(13, 25), F(13, 25))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
