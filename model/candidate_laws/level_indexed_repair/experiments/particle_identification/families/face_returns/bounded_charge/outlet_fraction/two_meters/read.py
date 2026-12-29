"""Two equally large collector panels, scored on the very same paid histories."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCES = (639, 5929)


def masks(outlets):
    first = set(outlets[::2])
    second = set(outlets[:215])
    assert len(first) == len(second) == 215 and len(first & second) == 108
    return first, second


def normalized(a, b):
    # Bounds for b/a when the standard a is strictly positive.
    assert 0 < a[0] <= a[1] and 0 < b[0] <= b[1]
    return b[0] / a[1], b[1] / a[0]


def verify():
    parent = run_path(str(HERE.parent / "read.py"))
    sites, rows, outlets = parent["graph"]()
    panels = masks(outlets)
    out = {}
    for held, file in ((False, "books.json.gz"), (True, "held.json.gz")):
        # Both ends of every working transfer, every collection door and its
        # first and last payer entries are checked before reusing the counts.
        parent["read"](sites, rows, outlets, held)
        with gzip.open(HERE.parent / file, "rt") as src:
            archive = json.load(src)
        n = archive["grants"]
        for arm, record in archive["rows"].items():
            u, shift = map(int, arm.split("/"))
            partial = 0
            tallies = Counter()
            for site, row in zip(archive["sites"], record["counts"], strict=True):
                partial += int(sum(row[:3]) % 3 != 0)
                for k, dest in enumerate(rows[site]):
                    if dest not in rows:
                        tallies[site, k] = row[k]
            assert sum(tallies.values()) == n and set(tallies) == set(outlets)
            counts = tuple(sum(tallies[door] for door in mask) for mask in panels)
            bounds = tuple(
                (
                    max(F(0), F(3 * m - 2 * partial, 3 * n)),
                    min(F(1), F(3 * m + 2 * partial, 3 * n)),
                )
                for m in counts
            )
            out[u, shift] = counts, bounds

    for shift in range(3):
        a, b = [out[u, shift][1] for u in SOURCES]
        alt = normalized(a[0], b[0])
        contiguous = normalized(a[1], b[1])
        assert alt[0] > contiguous[1]
        assert max(a[0][1], b[0][1]) < a[1][0]
    counts_a, a = out[639, 2]
    counts_b, b = out[5929, 2]
    assert counts_a == (63933, 151027) and counts_b == (73247, 76273)
    alt, contiguous = [normalized(a[i], b[i]) for i in (0, 1)]
    determinant = (
        a[0][0] * b[1][0] - b[0][1] * a[1][1],
        a[0][1] * b[1][1] - b[0][0] * a[1][0],
    )
    assert F("1.05300") < alt[0] <= alt[1] < F("1.24716")
    assert F("0.47684") < contiguous[0] <= contiguous[1] < F("0.53432")
    assert F("-0.26961") < determinant[0] <= determinant[1] < F("-0.19128")
    print("Two masks; source 639:", counts_a, "source 5929:", counts_b)
    print("Held ratio intervals:", alt, contiguous)
    print("Determinant:", determinant)
    return counts_a, counts_b, alt, contiguous


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
