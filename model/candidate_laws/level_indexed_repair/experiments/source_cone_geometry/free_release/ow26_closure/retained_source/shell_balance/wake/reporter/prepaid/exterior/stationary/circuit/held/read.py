"""Test the fourth observer against three fixed, previously checked worldlines."""

from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CIRCUIT = run_path(str(HERE.parent / "read.py"))
BASE = CIRCUIT["STATIONARY"]
ROSTER = (16, 20, 23, 113)


def future(p, q):
    return p != q and p[0] <= q[0] and p[1] <= q[1]


def valid_cell(e, cell, fixed, past):
    return all(
        cell != point
        and future(cell, point) == (e in past[f])
        and future(point, cell) == (f in past[e])
        for f, point in fixed.items()
    )


def grid_fit(past, fixed, held):
    levels = [sorted({p[i] for p in fixed.values()}) for i in (0, 1)]
    # Odd ranks identify boundaries, even ranks open intervals and exterior rays.
    ranks = {
        e: tuple(2 * axis.index(x) + 1 for axis, x in zip(levels, uv))
        for e, uv in fixed.items()
    }
    grid = list(product(*(range(2 * len(axis) + 1) for axis in levels)))
    alive = None
    counts = []
    for e in held:
        cells = [c for c in grid if valid_cell(e, c, ranks, past)]
        counts.append(len(cells))
        if e == (20, 1):
            initial = [
                tuple(
                    (
                        axis[(k - 1) // 2] if k else None,
                        axis[k // 2] if k < 2 * len(axis) else None,
                    )
                    for axis, k in zip(levels, cell)
                )
                for cell in cells
            ]
        if alive is None:
            alive = cells
        else:
            # Within one open interval, finitely many increasing values fit.
            alive = [
                c
                for c in cells
                if any(
                    all(a < b or a == b and a % 2 == 0 for a, b in zip(p, c))
                    for p in alive
                )
            ]
    assert alive
    return counts, initial


def held_points(case):
    # All these coordinates lie on one common piecewise-linear timelike curve.
    if case == "B2":
        return [(390, 5321), (391, 5322)]
    if case == "B3":
        return [(361, 3000), (362, 3001), (1600, 6310), (1601, 6311)]
    if case in ("B1", "Bjoint"):
        beginning = [(970 + j, 5330 + j) for j in range(4)]
        return (
            beginning[:2] if case == "B1" else beginning + [(1700, 6420), (1701, 6421)]
        )
    return [(900, 5324), (901, 5325)]


def first_box(initial):
    # Return the extreme coordinate values, including their unattained limits.
    def extrema(i):
        lower = [cell[i][0] for cell in initial]
        upper = [cell[i][1] for cell in initial]
        return min(lower), None if None in upper else max(upper)

    return extrema(0), extrema(1)


def check_all(points, past):
    for a, b in product(points, repeat=2):
        if a != b:
            assert points[a] != points[b] and future(points[a], points[b]) == (
                a in past[b]
            )


def main():
    data = BASE["read_archive"](BASE["EXTERIOR"] / "books.json.gz")
    all_held = set()
    boxes = {}
    for label, donor in zip(("B", "C"), data["donors"], strict=True):
        row = data["rows"][str(donor)]
        trials = [
            (label + str(i), row["trials"][str(i)]["tagged"]["words"]) for i in range(4)
        ]
        trials.append((label + "joint", row["joint"]))
        for case, words in trials:
            past = CIRCUIT["ancestry"](words, data["roster"], ROSTER)
            frozen = {e: CIRCUIT["moving_point"](e, case) for e in past if e[0] != 20}
            points = {e: (t - x, t + x) for e, (t, x, _) in frozen.items()}
            held = sorted(e for e in past if e[0] == 20)
            counts, initial = grid_fit(past, points, held)
            boxes[case] = first_box(initial)
            if case in ("B2", "B3"):
                assert all(cell[0] != (400, 400) for cell in initial)
            if case == "B2":
                assert all(cell[1] != (5320, 5320) for cell in initial)
            if case != "B2":
                default = (956, 957)
                us = {
                    "B1": (970, 971),
                    "B3": (361, 362, 1600, 1601),
                    "Bjoint": (961, 962, 963, 964, 1660, 1661),
                }.get(case, default)
                straight = {e: (u, 4 * u + 1500) for e, u in zip(held, us, strict=True)}
                check_all(points | straight, past)
            chosen = held_points(case)
            points.update(zip(held, chosen, strict=True))
            check_all(points, past)
            all_held.update(chosen)
            print(case, "cells per entry", counts)
    for a, b in pairwise(sorted(all_held)):
        assert a[0] < b[0] and a[1] < b[1]
    assert boxes["B3"] == ((360, 400), (2920, 3240))
    assert boxes["B2"] == ((360, 400), (5320, None))
    assert boxes["Bjoint"] == ((960, 1040), (5320, 5360))
    # Looser closed boxes already give incompatible upper/lower limits.
    assert (5320 - 3240) == 52 * (400 - 360)
    assert 14 * (5360 - 5320) == 960 - 400
    print("Ten complete four-station orders fit one common timelike track for 20.")
    print("A common straight track would need slope above 52 and below 1/14.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
