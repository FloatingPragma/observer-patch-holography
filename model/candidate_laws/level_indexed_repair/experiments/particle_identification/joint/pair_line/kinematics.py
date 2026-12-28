"""Exact kinematic and finite-interval checks for the held pair-line comparison."""

from fractions import Fraction as F


def outgoing(kappa, cosine):
    return 1 / (1 + kappa * (1 - cosine))


def inferred_kappa(ratio, cosine):
    return (1 / ratio - 1) / (1 - cosine)


def pair_invariant(kappa, first, second, crossing_cosine):
    return kappa**2 * first * second * (1 - crossing_cosine) / 2


def held_intervals(kappa_range, cos_range, second_range, crossing_range):
    lo, hi = kappa_range
    first_lo = outgoing(hi, cos_range[0])
    first_hi = outgoing(lo, cos_range[1])
    return (
        pair_invariant(lo, first_lo, second_range[0], crossing_range[1]),
        pair_invariant(hi, first_hi, second_range[1], crossing_range[0]),
    )


def main():
    one = F(1)
    first = outgoing(one, F(1, 2)), outgoing(one, F(-1, 2))
    assert first == (F(2, 3), F(2, 5))
    above, below = (pair_invariant(one, energy, F(2), -one) for energy in first)
    assert (above, below) == (F(4, 3), F(4, 5))
    assert 1 - 1 / above == F(
        1, 4
    )  # Squared speed of either produced charge in its pair frame.
    assert outgoing(one, 0) == F(1, 2) and outgoing(F(1, 2), 0) == F(2, 3)
    assert pair_invariant(one, one, one, -one) == 1
    assert pair_invariant(F(19, 20), one, one, -one) == F(361, 400)  # Binding B=m/10.
    assert (
        2 * F(2) * F(1, 2) * (1 - (-1)) == 4
    )  # Boosted two-ray pair mass squared in m².

    eps = F(1, 100)
    calibration = (
        inferred_kappa(F(505, 1000), -eps),
        inferred_kappa(F(495, 1000), eps),
    )
    assert calibration == (F(9900, 10201), F(10100, 9801))
    answers = []
    for c in (F(1, 2), F(-1, 2)):
        answers.append(
            held_intervals(
                calibration,
                (c - eps, c + eps),
                (F(198, 100), F(202, 100)),
                (-one, F(-98, 100)),
            )
        )
    assert answers[0][0] > F(119, 100) and answers[1][1] < F(89, 100)
    print(
        "Held 60° and 120° rays: frequencies 2/3 and 2/5 of the line, inverse invariants 4/3 and 4/5."
    )
    print(
        "At a resolved two-body conversion in the 60° arm, each daughter speed in its pair frame is c/2."
    )
    print(
        "With the specified joint calibration bounds: first invariant >1.19, second <0.89."
    )


if __name__ == "__main__":
    main()
