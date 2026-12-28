"""Determine the right singlet sectors compatible with a calibrated rate fraction."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path


def rate_fraction(high, low):
    return F(high, high + low)


def mixed_threshold(magnitudes):
    # These three affine inequalities extend to every distribution by averaging.
    for x in magnitudes:
        assert max(6 * x - 8, 10 * x - 24) <= x**2 <= 8 * x - 12
    # The two lower lines intersect at 4. Check both ends of each affine segment.
    for lo, hi, slope, intercept in [(2, 4, 6, -8), (4, 6, 10, -24)]:
        for mean in (lo, hi):
            assert 8 * mean - 12 <= F(5, 4) * (slope * mean + intercept)

    # Equal charge means leave the averaged chiral differences equal. An off-line
    # field with g=g'=b=1, a=-5/3 makes both differences vanish at the bound.
    d = (F(-5, 3) - 1) / 2
    right_rates = []
    for sample in [[2, 6], [4]]:
        right = sum(F(q, 6) ** 2 for q in sample) / len(sample)
        left = sum((F(q, 6) + d) ** 2 for q in sample) / len(sample)
        assert left == right
        right_rates.append(right)
    assert right_rates[0] / right_rates[1] == F(5, 4)


def main():
    here = Path(__file__).resolve()
    column = run_path(str(here.with_name("central.py")))["lean_column"]
    source = (here.parents[7] / "Lean/Screen/BaryonDimensionSix.lean").read_text()
    rows = list(
        zip(*(column(source, key) for key in ("q6", "weak", "triality")), strict=True)
    )
    lefts = [(q, colour) for q, weak, colour in rows if weak == 1]
    rights = [(q, colour) for q, weak, colour in rows if weak == 0]
    assert {abs(q) for q, _ in rights} == {2, 4, 6}
    assert all((colour == 0) == (abs(q) == 6) for q, colour in rights)
    table = {}
    for low, high in combinations_with_replacement((0, 2, 4, 6), 2):
        if high:
            table.setdefault(rate_fraction(high**2, low**2), set()).add((high, low))
    assert table == {
        F(1, 2): {(2, 2), (4, 4), (6, 6)},
        F(9, 13): {(6, 4)},
        F(4, 5): {(4, 2)},
        F(9, 10): {(6, 2)},
        F(1): {(2, 0), (4, 0), (6, 0)},
    }
    fractions = sorted(table)
    assert min(y - x for x, y in zip(fractions, fractions[1:])) == F(1, 10)

    lepton = set()
    linked_magnitudes = set()
    for (left, left_colour), (right, right_colour), sign in product(
        lefts, rights, (-1, 1)
    ):
        if right != left + 3 * sign:
            continue
        linked_magnitudes.add(sign * right)
        if abs(right) == 6:
            assert left_colour == right_colour == 0
            assert F(left, 6) + F(sign, 2) == F(right, 6) == sign
            lepton.add((sign, left, right))
    assert lepton == {(-1, -3, -6), (1, 3, 6)}
    assert linked_magnitudes == {2, 4, 6}
    mixed_threshold(linked_magnitudes)

    # One equally exposed lower channel can contain two different coloured singlets.
    assert all((q, c) in rights and (q + 3, c) in lefts for q, c in [(-4, -1), (-2, 1)])
    coloured_high = F(5, 12) * 4**2 + F(7, 12) * 2**2
    assert coloured_high == 9 and rate_fraction(coloured_high, 4) == F(9, 13)
    assert rate_fraction(4, F(1, 9) * 4) == F(9, 10)  # A neutral subpopulation in low.
    assert [
        code for code in table if rate_fraction(35, 17) <= code <= rate_fraction(37, 15)
    ] == [F(9, 13)]
    print("Right-rate fractions:", ", ".join(str(code) for code in fractions))
    print("At 9/13 and 9/10 a fixed high channel has |6Y_R|=6: lower Q=-1, upper Q=+1.")
    print(
        "At 9/13 an unresolved lower-channel mixture also fits with coloured charges only."
    )
    print(
        "The maximum right-rate ratio at equal mixed charge means is 5/4; an off-line beam attains it."
    )


if __name__ == "__main__":
    main()
