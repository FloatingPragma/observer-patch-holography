"""One sender's contribution to its neighbour's late receiving rate."""

from math import comb, exp, fsum, sqrt


def factors(spares, z):
    if not isinstance(spares, int) or spares < 0 or not 0 < z <= 1:
        raise ValueError(
            "Nonnegative integral transferable balance and a positive rate required"
        )
    total = comb(spares + 19, 19)
    mean = fsum(comb(spares - j + 18, 18) / total * z**j for j in range(spares + 1))
    # Given j halves on the pair, exactly j splits leave the sender funded.
    paid = fsum(
        j * comb(spares - j + 17, 17) / total * z**j for j in range(1, spares + 1)
    )
    return mean, paid


def rates(spares):
    z = exp(-1 / 32)
    a = exp(-3 / 16)
    lower = 3 * a / (1 + 2 * exp(-1 / 16))
    upper = a * exp((3 + sqrt(5)) / 32)
    mean, paid = factors(spares, z)
    return dict(
        mean=mean,
        paid=paid,
        ticks=[v * mean for v in (lower, upper)],
        incoming=[2 * v * paid / (165 * mean) for v in (lower, upper)],
    )
