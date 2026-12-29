"""Match both ends of every transfer before counting returns to a corner."""

from collections import Counter, deque
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path
from math import sqrt
import runpy

HERE = Path(__file__).resolve().parent


def match(words, roster, sites, source, initial):
    pages = {u: deque(bytes.fromhex(w)) for u, w in zip(sites, words, strict=True)}
    ring = sites[:6]
    next_door = dict(zip(ring, initial, strict=True))
    u = source
    path = [source]
    while u in next_door:
        door = pages[u].popleft()
        assert door == next_door[u]
        next_door[u] = (door + 1) % 3
        v = roster[str(u)][0][door]
        entry = pages[v].popleft()
        assert 3 <= entry <= 5 and roster[str(v)][1][entry - 3] == u
        path.append(v)
        u = v
    assert u in sites[6:] and not any(pages.values())
    return path


def measure():
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        data = json.load(stream)
    ring, rim = data["ring"], data["rim"]
    sites = ring + rim
    assert len(set(sites)) == 12 and len(data["priorities"]) == 2
    panels = []
    for cohort in data["priorities"]:
        assert cohort["blank"] == [] and len(cohort["flights"]) == 729
        roster = cohort["roster"]
        for i, u in enumerate(ring):
            assert set(roster[str(u)][0]) == {ring[i - 1], ring[(i + 1) % 6], rim[i]}
        counts = Counter()
        longest = 0
        for initial, rows in zip(
            product(range(3), repeat=6), cohort["flights"], strict=True
        ):
            for source, code in zip(ring[::2], rows, strict=True):
                path = match(cohort["books"][code], roster, sites, source, initial)
                for step, target in enumerate(path[2::2], start=1):
                    if target in ring:
                        assert target in ring[::2]
                        counts[source, step, target] += 1
                longest = max(longest, len(path) - 1)
        panels.append((counts, longest))
    assert panels[0] == panels[1]
    return ring[::2], *panels[0]


def calibration():
    # Positive, passive C3 filter with three distinct eigenvalues. The
    # corner overlaps with each Fourier eigenmode with probability 1/3.
    F = Fraction
    lam = [F(1, 5), F(2, 5), F(3, 5)]
    amplitudes = [sum(x**n for x in lam) / 3 for n in range(5)]
    b2, b3 = [amplitudes[n] / (3 ** (n - 1) * amplitudes[1] ** n) for n in (2, 3)]
    pair = (1 - b2) / 2
    triple = (1 - 3 * b2 + 2 * b3) / 6
    for x in lam:
        z = x / sum(lam)
        assert z**3 - z**2 + pair * z - triple == 0
    held = b3 - pair * b2 + triple
    assert amplitudes[4] == 27 * amplitudes[1] ** 4 * held
    assert b2 == F(7, 18)

    # The laboratory masses give a forecast for this particular amplitude-to-
    # mass assignment. They never enter the observed Level 202 counts.
    prior = runpy.run_path(str(HERE.parent / "flags/aliases.py"))
    roots = [sqrt(mass) for mass in prior["masses"]]
    weights = [x / sum(roots) for x in roots]
    predictions = [sum(x**n for x in weights) for n in (2, 3, 4)]
    assert all(0 < x < 1 for x in predictions)
    print(
        "Laboratory mass inputs give normalized power sums",
        *(f"{x:.7f}" for x in predictions),
    )


def main():
    corners, counts, longest = measure()
    rows = [(162, 81, 81), (54, 45, 18), (20, 13, 7), (6, 5, 2), (2, 1, 1), (1, 0, 0)]
    for i, source in enumerate(corners):
        for step, row in enumerate(rows, start=1):
            assert (
                tuple(counts[source, step, corners[(i + j) % 3]] for j in range(3))
                == row
            )
        assert (
            sum(
                n
                for (u, step, _), n in counts.items()
                if u == source and step > len(rows)
            )
            == 0
        )
    assert longest >= 13
    single_total = sum(rows[0])
    assert Fraction(single_total, 729) ** 2 == Fraction(144, 729)
    assert Fraction(144 - rows[1][0], 729) == Fraction(10, 81)
    assert Fraction(rows[1][1], rows[1][2]) ** 3 == Fraction(125, 8)
    assert rows[2][0] ** 2 - rows[1][0] * rows[3][0] == 76
    print(
        "2, 4, 6, 8 transfers returning to each source per 729 launches:",
        *(row[0] for row in rows[:4]),
    )
    print("Second return 54 vs Hermitian lower bound 144. Oriented loop ratio 125/8.")
    calibration()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
