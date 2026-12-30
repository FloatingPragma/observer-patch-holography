"""Bounds when the first receipt after an issue gets a bonus."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

BASE = run_path(str(Path(__file__).with_name("count_clock.py")))
LOG, PAIRS = BASE["LOG"], BASE["PAIRS"]


def trial(p, floor, margin):
    # All quantities in pilot periods. Clear denominators before relaxing.
    scale = 1200
    events, edges = [], []
    for u, book in LOG.items():
        events.extend((u, j) for j in range(len(book)))
        for j in range(len(book)):
            k = (j+1) % len(book)
            edges.append(((u, j), (u, k), margin-2*int(k == 0)))
        gaps = BASE["gaps"](book)
        starts = sum(n > 0 for n in gaps.values())
        indices = list(gaps)
        for i, j in zip(indices[-1:]+indices[:-1], indices):
            cost = Q(2, len(gaps))
            if starts:
                cost += p*(Q(2*int(gaps[j] > 0), starts)-cost)
            cost -= 2*int(j <= i)
            edges.append(((u, i), (u, j), cost))
            edges.append(((u, j), (u, i), -cost))
    edges.extend((a, b, floor) for b, a in PAIRS.items())
    scaled = [(a, b, round(scale*x)) for a, b, x in edges]
    assert all(v == scale*w for (_, _, v), (_, _, w) in zip(scaled, edges))
    dates = BASE["origins"](events, scaled)
    assert all(dates[b]-dates[a] >= w for a, b, w in scaled)


def check():
    for p, t in ((0, 0), (1, 0), (1, Q(1, 2))):
        trial(p, t, 0)
    trial(Q(1, 2), Q(1, 8), Q(1, 1200))
    print("Every interior floor between 0 and p/2 fits with variable flights.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
