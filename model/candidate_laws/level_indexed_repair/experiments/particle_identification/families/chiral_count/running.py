"""Enumerate the charged sectors inside the two common-scale response bounds."""

from fractions import Fraction as F
from itertools import combinations_with_replacement


def indices(doublets, singlets):
    weak = F(len(doublets), 2)
    hyper = 2 * sum(y * y for y in doublets) + sum(q * q for q in singlets)
    weak_anomaly = sum(doublets) / 2
    gravity = 2 * sum(doublets) + sum(singlets)
    cubic = 2 * sum(y**3 for y in doublets) + sum(q**3 for q in singlets)
    return weak, hyper, weak_anomaly, gravity, cubic


def main():
    # I<5/2 already excludes coloured weak multiplets (zero triality, d>=8)
    # and weak irreps of spin >=3/2. A lone triplet has integral hypercharge.
    assert F(-3, 4) / 2 % 1 != 0
    weak_cap, hyper_cap = F(5, 2), F(13, 2)
    # 2Y² <= 13/2 bounds each half-integer doublet Y to ±1/2 or ±3/2.
    # Exclude neutral singlets from enumeration: all sums are insensitive.
    doublet_y = [F(q, 2) for q in (-3, -1, 1, 3)]
    singlet_y = (-2, -1, 1, 2)
    spectra = set()
    for n in range(5):
        for ds in combinations_with_replacement(doublet_y, n):
            if sum(ds) != F(-3, 2):
                continue
            for size in range(7):  # each charged singlet costs at least one
                for ss in combinations_with_replacement(singlet_y, size):
                    i, s, weak, gravity, _ = indices(ds, ss)
                    if (
                        i < weak_cap
                        and s < hyper_cap
                        and weak == F(-3, 4)
                        and gravity == 0
                    ):
                        spectra.add((ds, ss))
    ordinary = ((F(-1, 2),) * 3, (1, 1, 1))
    assert spectra == {ordinary}
    ds, ss = ordinary
    for doublets, singlets, expected in [
        (ds, ss, (F(3, 2), F(9, 2))),
        (ds, (*ss, -1, 1), (F(3, 2), hyper_cap)),
        ((*ds, F(-1, 2), F(1, 2)), ss, (weak_cap, F(11, 2))),
    ]:
        i, s, weak, gravity, cubic = indices(doublets, singlets)
        assert (i, s) == expected
        assert (weak, gravity, cubic) == (F(-3, 4), 0, F(9, 4))
    # Three quark families and one colourless complex scalar doublet.
    quark_square = 3 * (6 * F(1, 6) ** 2 + 3 * F(-2, 3) ** 2 + 3 * F(1, 3) ** 2)
    assert quark_square == F(11, 2)

    def slopes(i, s):
        return (
            F(22, 3) - F(2, 3) * (F(9, 2) + i) - F(1, 6),
            F(2, 3) * (quark_square + s) + F(1, 6),
        )

    assert slopes(weak_cap, hyper_cap) == (F(5, 2), F(49, 6))
    assert slopes(*indices(ds, ss)[:2]) == (F(19, 6), F(41, 6))
    print(
        "One charged spectrum inside both open budgets. "
        "A vectorlike pair attains each boundary with the other bound strict."
    )


if __name__ == "__main__":
    main()
