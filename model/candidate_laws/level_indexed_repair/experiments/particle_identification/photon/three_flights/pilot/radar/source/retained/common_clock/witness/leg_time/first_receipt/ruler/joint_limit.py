"""Test the four-payment time budget with the joined apparatus' grounded work ruler."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "apparatus.py"))
BOOK = run_path(str(HERE / "read.py"))
BOUND = run_path(str(HERE / "limits.py"))
# Observer 1950's bounding receipt ordinals, verified in feedback/read.py.
CEILING = Fraction(4195416 - 370, 2**21)


def counters(route):
    return Counter(tuple(sorted(e)) for e in pairwise(route))


def total(multiplicity, lengths):
    return tuple(
        sum(n * lengths[e][i] for e, n in multiplicity.items()) for i in (0, 1)
    )


def compare(data, dates, width, dose):
    paths = {}
    for key in dates:
        sector, target = key
        row = data[f"{sector}/{target}/{width}"]
        _, _, bank, ix = LAB["opening"](width, sector, target)
        if not paths:
            loc, near = ix, bank.near[:-1].copy()
        else:
            assert loc == ix and np.array_equal(near, bank.near[:-1])
        assert row["route"][0] == row["route"][-1] == 1950 and target in row["route"]
        for u, peers in zip(row["sites"], row["peers"], strict=True):
            assert [ix[v] for v in peers] == list(near[loc[u]])
        paths[key] = counters(row["route"])
    f, r, b = BOOK["F"], BOOK["R"], BOOK["B"]
    four = counters((f, r, f, b, f))
    edges = set(four).union(*paths.values())
    for u, v in edges:
        assert loc[u] in near[loc[v]] and loc[v] in near[loc[u]]
    lengths = BOUND["price"](
        loc, near, {e: (e,) for e in edges}, complete_cut=False, dose=dose
    )

    def difference(faster, slower):
        a, b = paths[faster], paths[slower]
        # In the limit the same undirected edge has the same price in both
        # forks. The general finite-dose bounds allow different terminal
        # stocks and rotor phases and apply separately on each opening.
        if dose is None:
            a, b = a - b, b - a
        return BOOK["contrast"](total(a, lengths), total(b, lengths))

    short, long = (2, 1603), (4, 1603)
    slope = BOOK["slope"](dates[long] - dates[short], difference(short, long))
    price = total(four, lengths)
    threshold = tuple(x * y for x, y in zip(slope, price, strict=True))
    shared = sum((paths[short] & paths[long]).values())
    assert (paths[short].total(), paths[long].total(), shared) == (38, 46, 34)
    for sector in (2, 4):
        t = (sector, 189)
        delta = difference(short, t)
        assert delta[0] > 0
        predicted = tuple(
            dates[short] + s * d for s, d in zip(slope, delta, strict=True)
        )
        assert (
            dates[t] - Fraction(1, 2)
            < predicted[0]
            <= predicted[1]
            < dates[t] + Fraction(1, 2)
        )
    print(
        width,
        dose,
        "slope",
        *map(float, slope),
        "four-leg floor",
        *map(float, threshold),
        "observer upper",
        float(CEILING),
        flush=True,
    )
    return threshold


def main():
    data = BOOK["load"](HERE / "purchases.json.gz")
    dates = BOOK["times"]()
    for w in (2, 3):
        for dose in (None, 2**18, 2**21):
            low, high = compare(data, dates, w, dose)
            if (w, dose) == (3, 2**18):
                assert low < CEILING < high
            else:
                assert low > CEILING
            if dose is None:
                lower_decimal = 200360422 if w == 2 else 200045838
                assert lower_decimal < low * 10**8 <= high * 10**8 < lower_decimal + 1
                print(
                    "largest compatible early contrast (upper)",
                    float(4 * CEILING / low),
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
