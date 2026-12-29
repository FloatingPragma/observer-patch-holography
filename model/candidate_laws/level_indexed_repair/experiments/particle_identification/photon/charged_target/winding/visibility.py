"""Compute the phase-contrast ceilings of independently retained which-route records."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
RING, R = READ["RING"], READ["R"]


def distribution(rows, case, sign, retained, selector):
    out = Counter()
    for tags, weight in (("ordered", selector), ("joined", 1 - selector)):
        row = rows[f"{case}/{sign}/{tags}/source"]
        path, pages = READ["trace"](row)
        assert path.index(RING[3]) < path.index(R) < path.index(READ["X"])
        if retained == "relay":
            key = tuple(pages[R] or ())
            assert bytes.fromhex(row["events"][str(R)][2])[0] >> 3 == 7
        else:
            # The first receipt names the same physical station's incoming door.
            before, _, word = row["events"][str(RING[3])]
            code = bytes.fromhex(word)[0] % 8
            assert before == 0 and 3 <= code < 6
            key = row["priority"][str(RING[3])][code - 3]
        out[key] += weight
    return +out


def main():
    for rows in READ["load"](HERE / "books.json.gz").values():
        for case in ("flight", "blank"):
            for selector in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1)):
                for retained in ("relay", "midpoint"):
                    a, b = [
                        distribution(rows, case, s, retained, selector) for s in (-1, 1)
                    ]
                    shared = a.keys() & b.keys()
                    assert sum(a.values()) == sum(b.values()) == 1
                    # Each common symbol has exactly equal probabilities. The
                    # square-root overlap thus equals its summed probability.
                    assert all(a[k] == b[k] for k in shared)
                    overlap = sum((a[k] for k in shared), F(0))
                    assert overlap == (1 - selector if retained == "relay" else 0)
                    best = sum(max(a[k], b[k]) for k in a.keys() | b.keys()) / 2
                    assert best == 1 - overlap / 2
    print(
        "Five selector weights, both rings senses and both optical histories: "
        "relay overlap 1−η, retained midpoint-door overlap zero."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
