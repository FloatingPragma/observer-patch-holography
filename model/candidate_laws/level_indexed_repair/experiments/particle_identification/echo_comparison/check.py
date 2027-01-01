"""Reconstruct first displays and count the paid hops on their actual paths."""

from bisect import bisect_left
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np

DISPATCH = Path(__file__).resolve().parents[2] / "common_readings" / "dispatch"
R = run_path(str(DISPATCH / "read.py"))
A, B, C = 0, 32, 781

# Author, displayed mark, reader, first receipt displaying it, previous mark,
# number of paid hops. In each block first the three legs through B, then
# the two through C. Paths are for exact displayed marks, not older thresholds.
EARLY = (
    (A, 2301, B, 2089, 2295, 14),
    (B, 2094, A, 2347, 2088, 14),
    (A, 2349, B, 2118, 2343, 14),
    (A, 2298, C, 665, 2292, 27),
    (C, 663, B, 2119, 661, 13),
)
LATE = (
    (A, 3351, B, 2827, 3350, 26),
    (B, 2825, A, 3361, 2822, 22),
    (A, 3359, B, 2834, 3357, 48),
    (A, 3354, C, 834, 3336, 35),
    (C, 835, B, 2833, 832, 17),
)


def replay():
    bank = R["acquire"](1477, False)
    prior = json.loads((DISPATCH / "results.json").read_text())[0]
    assert sha256(bank.tape).hexdigest() == prior["tape_sha256"]
    books = {
        int(u): R["journal"](bank.a, u, bank.words(u))
        for u in np.flatnonzero(bank.a.active)
    }
    paths = R["Paths"](books, bank.a)
    for source in (A, B, C):
        marks = paths.marks(source)
        for u, k, v, j, before, hops in EARLY + LATE:
            if u != source:
                continue
            line = paths.row(marks, v)
            assert bisect_left(line, k) + 1 == j
            assert (line[j - 2], line[j - 1]) == (before, k)
            route = paths.trace(marks, u, k, v, j)
            assert len(route) == hops
            assert route[0][:3] == (u, k, k) and route[-1][-2:] == (v, j)
            assert all(marks[paths.start[x] + i] == k for x, _, i, _, _ in route)
            print(u, k, "first displayed at", v, j, "via", hops, "payments", flush=True)


def compare(shorter, longer):
    """Check the endpoint ordering that strictly separates two duration sums."""
    # Each duration is between reader[j-1] - author[k+1] and reader[j] - author[k].
    # Subtract the upper bounds on the short side from the lower on the long side.
    plus, minus = [], []
    for u, k, v, j, *_ in shorter:
        plus.append((u, k))
        minus.append((v, j))
    for u, k, v, j, *_ in longer:
        plus.append((v, j - 1))
        minus.append((u, k + 1))
    assert Counter(u for u, _ in plus) == Counter(u for u, _ in minus)
    gaps = []
    for (u, i), (v, j) in zip(sorted(minus), sorted(plus), strict=True):
        assert u == v and i <= j
        if i < j:
            gaps.append((u, i, j))
    assert gaps
    return gaps


def control():
    """A one-receipt change makes these ten selected windows consistent."""
    dates = {}
    for u, credits, times in (
        (A, [2298, 2299, 2301, 2302, 2346, 2347, 2349, 2350, 3351, 3352, 3354,
             3355, 3359, 3360, 3361], [1, 2, 3, 4, 5, 12, 13, 14, 15, 18, 19, 20, 21, 22, 23]),
        (B, [2088, 2089, 2094, 2095, 2117, 2118, 2119, 2825, 2826, 2827, 2833, 2834],
         [1, 7, 8, 9, 10, 17, 18, 19, 20, 21, 22, 39]),
        (C, [663, 664, 665, 833, 834, 835, 836], [1, 10, 11, 12, 29, 30, 31]),
    ):
        assert credits == sorted(set(credits)) and times == sorted(set(times))
        dates.update({(u, k): t for k, t in zip(credits, times, strict=True)})
    delays = {(A, B): 3, (B, A): 3, (A, C): 9, (C, B): 8}
    for u, k, v, j, *_ in EARLY + LATE:
        d = delays[u, v]
        if (u, k) == (C, 835):
            j += 1
        assert max(dates[u, k] + d, dates[v, j - 1]) < min(dates[u, k + 1] + d, dates[v, j])


def check():
    assert [(u, v) for u, _, v, *_ in EARLY] == [(u, v) for u, _, v, *_ in LATE]
    assert compare(EARLY[:3], EARLY[3:]) == [(A, 2299, 2301), (A, 2347, 2349), (B, 2089, 2094)]
    assert compare(LATE[3:], LATE[:3]) == [(A, 3352, 3354), (C, 834, 835)]
    for rows, expected in ((EARLY, (42, 40)), (LATE, (96, 52))):
        assert (sum(x[-1] for x in rows[:3]), sum(x[-1] for x in rows[3:])) == expected
    control()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    replay()
