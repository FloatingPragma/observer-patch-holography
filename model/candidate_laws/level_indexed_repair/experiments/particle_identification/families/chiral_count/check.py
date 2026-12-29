"""Exact charge, anomaly and running budgets at a common unbroken scale."""

from fractions import Fraction as F
from itertools import product


def colour(p, q):
    dimension = (p + 1) * (q + 1) * (p + q + 2) // 2
    casimir = F(p * p + p * q + q * q + 3 * p + 3 * q, 3)
    return dimension, dimension * casimir / 8


def quark_budget():
    # One family of left Weyl fields, in fundamental-index-1/2 units.
    multiplets = [(2, F(1, 6)), (1, F(-2, 3)), (1, F(1, 3))]
    weak_y = colour_y = grav_y = cubic_y = weak_index = colour_index = 0
    for weak, y in multiplets:
        tw = F(weak * (weak**2 - 1), 12)
        weak_y += 3 * tw * y
        colour_y += F(weak, 2) * y
        grav_y += 3 * weak * y
        cubic_y += 3 * weak * y**3
        weak_index += 3 * tw
        colour_index += F(weak, 2)
    return tuple(
        3 * x for x in (weak_y, colour_y, grav_y, cubic_y, weak_index, colour_index)
    )


def main():
    aw, ac, ag, ay, iw, ic = quark_budget()
    assert (aw, ac, ag, ay, iw, ic) == (F(3, 4), 0, 0, F(-9, 4), F(9, 2), 6)
    assert 11 - F(2, 3) * ic == 7
    # Spacing one and width 2j <= 2 imply at most three weak weights.
    allowed = {
        (w, F(lo + hi, 2))
        for lo in range(-1, 2)
        for hi in range(lo, 2)
        for w in [hi - lo + 1]
    }
    assert allowed == {(1, 0), (1, 1), (1, -1), (2, F(1, 2)), (2, F(-1, 2)), (3, 0)}

    # Dimension and index are coordinatewise increasing for nonnegative weights.
    for edge in [(4, 0), (0, 4)]:
        d, index = colour(*edge)
        assert d > 8 and index > F(21, 4)
    triality_zero = {
        colour(p, q)
        for p, q in product(range(4), repeat=2)
        if (p - q) % 3 == 0 and (p, q) != (0, 0)
    }
    assert min(d for d, _ in triality_zero) == 8
    assert {(d, t) for d, t in triality_zero if t < F(21, 4)} == {(8, 3)}

    def weak_counts(scalar_cost):
        # Even without scalar cost b2 <= 13/3 - (N- + N+ + 4T)/3.
        rows = set()
        for minus, plus, triplets in product(range(14), range(14), range(4)):
            if aw + F(plus - minus, 4) != 0:
                continue
            weak_index = iw + F(plus + minus, 2) + 2 * triplets
            if F(22, 3) - F(2, 3) * weak_index - scalar_cost > 0:
                rows.add((minus, plus, triplets))
        return rows

    rows = weak_counts(F(1, 6))
    assert weak_counts(0) == rows
    assert rows == {(3 + n, n, t) for n in range(5) for t in range(3) if n + 2 * t <= 4}
    assert all(max(row) < 8 for row in rows)
    for minus, plus, _ in rows:
        assert -(ag + plus - minus) == 3
        assert -(ay + F(plus - minus, 4)) == 3
    # Equal positive/negative indices and the strict colour budget.
    octet_pairs = [n for n in range(4) if 7 - F(2, 3) * 2 * 3 * n > 0]
    assert octet_pairs == [0, 1]
    # Three ordinary copies attain the bounds on the two signed excesses.
    assert F(22, 3) - F(2, 3) * (iw + F(3, 2)) - F(1, 6) == F(19, 6)
    print(
        f"{len(rows)} weak multiplicity triples under the necessary bounds; "
        "net colourless doublets = 3; net conjugate charged singlets = 3."
    )


if __name__ == "__main__":
    main()
