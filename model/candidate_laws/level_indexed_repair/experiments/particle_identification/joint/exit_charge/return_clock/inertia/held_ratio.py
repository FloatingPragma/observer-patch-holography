"""Held stopping-energy predictions on a fixed, explicitly conditional calibration."""

from decimal import Decimal, localcontext
from fractions import Fraction as F


def rest_energies(ratio):
    # First trial: light and heavy stopping works 2/3 and 1/3 of one common unit.
    if ratio <= 2:
        raise ValueError(
            "A finite positive mass pair on this assignment requires r > 2."
        )
    light = 1 / (2 * (ratio - 2))
    heavy = ratio * light
    assert F(2, 3) * (F(2, 3) + 2 * light) == F(1, 3) * (F(1, 3) + 2 * heavy)
    return light, heavy


def held_bounds(ratio, light_work=F(4, 3)):
    light, heavy = rest_energies(ratio)
    square = light_work * (light_work + 2 * light)
    with localcontext() as ctx:
        ctx.prec = 40
        value = square + heavy**2
        root = (Decimal(value.numerator) / Decimal(value.denominator)).sqrt()
        y = F(root) - heavy
        scale = 10**8
        n = y.numerator * scale // y.denominator
    lo, hi = F(n, scale), F(n + 1, scale)
    assert lo >= 0 and lo * (lo + 2 * heavy) <= square <= hi * (hi + 2 * heavy)
    return lo, hi


def main():
    ratios = (F(3), F("206.7683"), F("3477.23"))
    predictions = [held_bounds(r) for r in ratios]
    for r, (lo, hi) in zip(ratios, predictions, strict=True):
        print(
            f"r={float(r):.4f}: second heavy stopping work in [{float(lo):.8f}, {float(hi):.8f}]"
        )
    assert all(lo > F(2, 3) for lo, _ in predictions)
    assert all(
        earlier[1] < later[0] for earlier, later in zip(predictions, predictions[1:])
    )
    ceiling = rest_energies(ratios[1])[0] - rest_energies(ratios[2])[0]
    assert 0 < ceiling < F(23, 10000)
    print("All predicted works use the same unit as the first two stopping readings.")


if __name__ == "__main__":
    main()
