"""Test the whole journal, including the inactive and held-out shutter settings."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
step = runpy.run_path(str(HERE.parent / "check_step.py"))
phase = runpy.run_path(str(HERE.parents[3] / "check.py"))
book, words = step["read_archive"], step["read_words"]
G, T = step["G"], step["T"]


def numerator(row):
    values = words(row, 230854, (25405, 51546), 12)
    return 8 * (values[1] - values[3]) - values[0] + values[2]


def main():
    phase["read"]()
    data = book(HERE.parents[4] / "three_apertures/books.json.gz")
    books = data["books"]
    assert len(data["rosters"]) == 55
    assert all(books[f"dark/{k}"] == books["dark/0"] for k in range(8))
    chamber = book(HERE.parent / "books.json.gz")
    positive = numerator(chamber["imag-plus"])
    negative = numerator(chamber["imag-minus"])
    assert positive == -negative and positive > 0
    assert not numerator(chamber["left-spill"])
    cohorts = Counter()
    totals = [0] * 8
    for sector, sense in product(range(6), (1, -1)):
        rows = [books[f"{sector}/{sense}/{mask}"] for mask in range(8)]
        key = 1 << (sector - 2) if sense == -1 and 2 <= sector <= 4 else 0
        assert (rows[0] != rows[7]) == bool(key)
        for m, row in enumerate(rows):
            # Exact equality of all address-to-word maps before any decoding.
            assert row == rows[key if m & key else 0]
            _, incoming = phase["decode"](row, data["rosters"])
            assert incoming[160] == ([417, 167] if m & key else [167])
            totals[m] += positive if incoming[160][0] == 417 else 0
        for i, j in ((1, 2), (2, 4), (4, 1)):
            none, left, right, pair = (rows[m] for m in (0, i, j, i | j))
            assert (pair == left and none == right) or (pair == right and none == left)
        cohorts[key] += 1
    assert cohorts == {0: 9, 1: 1, 2: 1, 4: 1}
    # Model a loader choosing the positive standard for each hit. This
    # predicts a report using real calibration codes; no transfer is assumed.
    means = [F(n, 12 * 3 * G * T) for n in totals]
    assert all(means[m] == m.bit_count() * means[1] for m in range(8))
    assert F(42666, 1000) < means[3] < F(42667, 1000)
    assert means[3] ** 2 > F(128**2, 27)
    for i, j in ((1, 2), (2, 4), (4, 1)):
        assert means[i | j] - means[i] - means[j] + means[0] == 0
    # Exposing the mask to the loader breaks the premise, even with
    # identical incidence, no response to misses, and the same standards.
    assert (-means[3] - means[1] - means[2]) ** 2 > F(128**2, 27)
    # Bound per enrolled preparation on any one of four arm errors.
    assert F(61584, 10000) ** 2 < F(128**2, 27 * 16)
    print("96 complete shutter records, 8 blanks, 36 pair identities.")
    print(
        "Hit-triggered standard: raw pair %.6f, mixed difference 0." % float(means[3])
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
