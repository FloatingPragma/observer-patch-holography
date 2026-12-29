"""Reconstruct the source-background forecast from both openings' paired journals."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ANNULUS = HERE.parent


def slope_pattern(comparison):
    """Both cohorts must distinguish the two enrolled source settings."""
    return tuple(int(all(cut["changedBySide"])) for cut in comparison["cuts"])


def main():
    # Rebuild both cohorts at each cut from the native paid archives.
    compare = run_path(str(ANNULUS / "read.py"))["check"]
    results = compare()["backgroundComparisons"]
    assert len(results) == 16
    for seed in (1500, 1502):
        patterns = [slope_pattern(results[f"{seed}/{mask}"]) for mask in range(8)]
        expected = (
            [(0, 0, 0), (0, 1, 1), (0, 0, 0), (1, 1, 0),
             (0, 0, 0), (0, 0, 1), (0, 0, 0), (0, 1, 0)]
            if seed == 1500 else [(1, 1, 1)] * 8
        )
        assert patterns == expected
        remainder = tuple(x - y - z for x, y, z in
                          zip(patterns[1], patterns[5], patterns[7], strict=True))
        assert remainder == ((0, 0, 0) if seed == 1500 else (-1, -1, -1))
        print(f"{seed}: eight backgrounds verified; slope remainder {remainder}")
    # Each of the nine observed digits matters to the first identity.
    enrolled = [list(slope_pattern(results[f"1500/{mask}"])) for mask in (1, 5, 7)]
    for row, cut in product(range(3), repeat=2):
        swapped = [digits.copy() for digits in enrolled]
        swapped[row][cut] = 1 - swapped[row][cut]
        assert any(x != y + z for x, y, z in zip(*swapped, strict=True))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
