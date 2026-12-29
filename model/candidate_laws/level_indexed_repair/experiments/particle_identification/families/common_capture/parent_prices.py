"""Test two proposed stopping-energy readings on the same payer's measured outlet pairs."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
TRI = HERE.parents[1] / "joint/exit_charge/return_clock/two_products/triangle"
BASE = runpy.run_path(str(TRI / "read.py"))["BASE"]


def terminal_pair(row, rim):
    gains = BASE["terminal_savings"](row["cold"], row["cuts"][-1]["panel"], rim)
    amounts = {}
    for site, saved, labels in zip(rim, gains, BASE["TASKS"], strict=True):
        if any(saved):
            assert tuple(saved) == (1, 1, 1)
            selected = sum(
                v for v, sign in zip(saved, labels, strict=True) if sign == 1
            )
            amounts[site] = F(selected, 3), F(sum(saved), 3)
    return amounts


def main():
    data = BASE["load"](TRI / "books.json.gz")
    ref = 33363974
    assert data["ring"][2] == 33363969 and len(data["groups"]) == 2
    expected = [
        {ref: (1, 1), 32674310: (F(1, 3), 1)},
        {ref: (1, 1), 33358343: (F(2, 3), 1)},
    ]
    for group in data["groups"]:
        pairs = []
        for k, partner in enumerate((32674310, 33358343)):
            row = group["cases"][f"{k}/2"]
            assert row["grants"] == [33363969] * 2
            actual = terminal_pair(row, data["rim"])
            assert actual == expected[k]
            pairs.append((actual[partner][0], actual[ref][0]))
        # Coefficients of arbitrary values a,b for the two task labels.
        # The first coefficient is metered directly; all three tasks save one.
        for (part_x, part_y), npos in zip(pairs, (1, 2), strict=True):
            assert (part_y, 1 - part_y) == (1, 0)
            assert (part_x, 1 - part_x) == (F(npos, 3), F(3 - npos, 3))
        (x, y), (z, w) = pairs
        assert y == w and x != z
        reference = (x * z - y * y) / (2 * y)
        parent = (1 + y / x) * reference + (x + y) ** 2 / (2 * x)
        assert (reference, parent) == (F(-7, 18), F(10, 9))
        # S = P A + P - 2R in any isolated, common-parent two-body channel.
        # Test swapping the reference assignment independently at each setting.
        for swap0, swap1 in product((False, True), repeat=2):
            a, b = (y, x) if swap0 else (x, y)
            c, d = (w, z) if swap1 else (z, w)
            s0, s1 = a + b, c + d
            asym0, asym1 = (a - b) / s0, (c - d) / s1
            slope = (s1 - s0) / (asym1 - asym0)
            assert slope < max(s0, s1)  # Positive daughter masses require P>S.
        # Hypothetical independent absolute errors in the stated energy unit.
        eps = F(1, 100)
        min_ds = z + w - x - y - 4 * eps
        min_contrast = (
            (y - x - 2 * eps) / (x + y + 2 * eps)
            + (w - z - 2 * eps) / (z + w + 2 * eps)
        ) / 2
        assert min_ds > 0 and min_contrast * min_ds > F(9, 100) > 2 * eps
    print("Both priority orders: same positive-task reading 1; partners 1/3 and 2/3.")
    print("Common-parent fit gives R=-7/18. No reassignment yields a physical fit.")
    print("Unsigned savings (1,1) on both settings are compatible with every R=M>0.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
