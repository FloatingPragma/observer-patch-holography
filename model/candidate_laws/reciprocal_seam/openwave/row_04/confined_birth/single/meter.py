"""One pointer with three contacts, including back action on the free oscillation."""

from fractions import Fraction as Q
from math import erfc, sqrt

WEIGHTS = (Q(9, 7), -Q(11, 7), Q(9, 7))
THRESHOLD = Q(15, 14)


def pulse(p, weights=WEIGHTS):
    # Basis is constant G, oscillating contribution e, drift v, pointer Q, P.
    # [e,v]=i K. Work in the same orientation throughout the appointment.
    K = 42 * p

    def column(g, e, v, x, y):
        for i, w in enumerate(weights):
            x += w * (g + e)
            v -= K * w * y
            if i != len(weights) - 1:
                v -= Q(7, 9) * e
                e += v
        return [g, e, v, x, y]

    return list(
        map(list, zip(*(column(*(Q(i == j) for j in range(5))) for i in range(5))))
    )


def error(centre, write, sigma):
    def below(x):
        return 0.5 * erfc(float(centre - x) / (sqrt(2) * sigma))

    if write == 0:
        return below(-THRESHOLD) + 1 - below(THRESHOLD)
    return below(THRESHOLD) if write > 0 else 1 - below(-THRESHOLD)


def instrument(apertures):
    banks = []
    for p, centres in sorted(apertures.items()):
        T = pulse(p)
        free = pulse(p, [0] * 3)
        shear = Q(99, 49) * 42 * p
        assert T[:3] == free[:3] and T[3] == [1, 0, 0, 1, shear] and T[4] == free[4]
        assert pulse(p, [1, -1, 1])[3][1:3] != [0, 0]
        raw = sqrt(1 / 16 + float(2 * shear) ** 2)

        def worst(s):
            return max(error(g, w, s) for g, w in centres)

        banks.append(
            dict(
                p=str(p),
                shear=str(shear),
                patterns=len(centres),
                corrected_worst=round(worst(0.25), 10),
                uncompensated_worst=round(worst(raw), 10),
            )
        )
    return banks
