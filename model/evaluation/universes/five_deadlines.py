"""Conditional duplicate deadlines from Ada's acknowledgment credits in Universes.

The input contains no detection of a second image. No repair law runs here.
"""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path


# muellerberndt/universes, data/five-source-records.json (raw bytes, including LF).
SOURCE = "21729d15d00cf973709c41dec8effdd68db150be"
SHA256 = "4b3444adfdbdc753cb0a202288ff33946962b20c388b8da337ef42eb3c8ba5bd"
PAIRS = tuple(a + b for a, b in combinations("ABCDE", 2))

# Number of pair pages in each case, in increasing seed order within each row.
SEEDS = {4: range(1, 17), 5: (1, 2, 3, 4, 17, 18, 19, 20), 202: range(1, 5)}
COVERAGE = {
    (4, "single"): (9, 7, 9, 9, 9, 9, 9, 8, 7, 9, 9, 9, 9, 8, 8, 9),
    (4, "opposite"): (10, 9, 9, 10, 10, 10, 10, 9, 10, 9, 10, 9, 9, 10, 10, 10),
    (5, "single"): (9, 7, 9, 9, 9, 9, 8, 8),
    (5, "opposite"): (9, 9, 10, 10, 10, 9, 10, 10),
    (202, "single"): (6, 7, 7, 7),
    (202, "opposite"): (6, 6, 7, 6),
}

# Only opposite runs have all ten pages. Keyed by level and seed, in PAIRS order.
CREDITS = {
    (4, 1): (79, 88, 106, 82, 85, 103, 58, 100, 160, 115),
    (4, 4): (169, 76, 88, 106, 124, 115, 136, 88, 121, 109),
    (4, 5): (127, 127, 121, 124, 103, 88, 85, 82, 58, 55),
    (4, 6): (94, 124, 124, 76, 139, 139, 100, 130, 121, 151),
    (4, 7): (70, 121, 79, 109, 118, 82, 136, 124, 139, 106),
    (4, 9): (127, 73, 97, 82, 136, 118, 118, 97, 82, 97),
    (4, 11): (79, 79, 145, 121, 70, 109, 121, 112, 79, 118),
    (4, 14): (43, 88, 133, 76, 91, 133, 127, 118, 94, 106),
    (4, 15): (61, 130, 106, 79, 133, 157, 79, 133, 148, 112),
    (4, 16): (115, 112, 112, 103, 175, 115, 154, 106, 85, 103),
    (5, 3): (181, 64, 139, 205, 259, 163, 205, 76, 229, 205),
    (5, 4): (340, 151, 175, 211, 247, 229, 271, 175, 235, 217),
    (5, 17): (250, 244, 214, 154, 280, 163, 166, 250, 244, 79),
    (5, 19): (250, 250, 250, 307, 190, 202, 157, 235, 193, 247),
    (5, 20): (205, 193, 259, 208, 127, 280, 208, 259, 223, 295),
}


def deadlines(credits):
    """Bound the first and second returns under the duplicate-image hypothesis."""
    if len(credits) != len(PAIRS) or any(type(t) is not int or t <= 0 for t in credits):
        raise ValueError("Need all ten positive Ada credits")
    first = max(min(x, y) for (a, x), (b, y) in combinations(zip(PAIRS, credits), 2)
                if set(a).isdisjoint(b))
    return first, max(credits)


def unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate JSON key")
    return result


def extract(cases):
    """Check page identities within each run. Ignore every other clock."""
    counts, complete = {}, {}
    for case in cases:
        level, mode, seed = case["level"], case["mode"], case["seed"]
        key = level, mode, seed
        if (type(level) is not int or type(seed) is not int or key in counts
                or (level, mode) not in COVERAGE or seed not in SEEDS[level]):
            raise ValueError("Repeated or unknown case")
        sources = case["sources"]
        if (case["readers"][0] != ["0", 0] or len(sources) != 5
                or len(set(map(tuple, sources))) != 5):
            raise ValueError("Wrong reader or sources")
        pages = case["pages"]
        ids = [p["id"] for p in pages.values()]
        if (not pages.keys() <= set(PAIRS) or len(set(ids)) != len(ids)
                or any(not isinstance(i, str) or not i.isdecimal() for i in ids)):
            raise ValueError("Invalid pair or repeated page")
        counts[key] = len(pages)
        if len(pages) == 10:
            if mode != "opposite":
                raise ValueError("Unexpected complete single case")
            complete[level, seed] = tuple(pages[k]["ada"] for k in PAIRS)
            deadlines(complete[level, seed])
    if len(counts) != sum(map(len, COVERAGE.values())):
        raise ValueError("Missing cases")
    coverage = {key: tuple(counts[key + (s,)] for s in SEEDS[key[0]]) for key in COVERAGE}
    return coverage, complete


def verify(raw):
    """Check an optional local archive against the complete offline extract."""
    if sha256(raw).hexdigest() != SHA256:
        raise ValueError("Wrong five-source archive SHA-256")
    data = json.loads(raw, object_pairs_hook=unique)
    if extract(data["cases"]) != (COVERAGE, CREDITS):
        raise ValueError("Extract differs from archive")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", type=Path)
    args = parser.parse_args()
    if args.archive:
        verify(args.archive.read_bytes())
    print("level mode complete incomplete total")
    for (level, mode), sizes in COVERAGE.items():
        n = sizes.count(10)
        print(level, mode, n, len(sizes) - n, len(sizes))
    print("level seed first_bound second_bound (Ada credits)")
    for (level, seed), credits in CREDITS.items():
        print(level, seed, *deadlines(credits))
