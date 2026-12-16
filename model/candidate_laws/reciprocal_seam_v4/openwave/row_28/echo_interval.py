"""Conditional predictions from three complete returns on a single affine clock."""

from fractions import Fraction as F
import json
from math import exp, expm1, log
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")


def ratios(start, distance, ratio):
    """exp(h q) for optical displacement in units of the interval width.

    With start=None use the expanding half-line and units of the
    initial distance to the future tip instead.
    """
    out = []
    for i in range(3):
        if start is None:
            tail = 1 - distance * ratio**i
            if tail <= 0:
                raise ValueError("no complete echo")
            out.append(1 / tail)
        else:
            odds = start * ratio**i
            x = odds / (1 + odds)
            if x + distance >= 1:
                raise ValueError("no complete echo")
            out.append(1 + distance / (x * (1 - x - distance)))
    return out


def bin_number(value, ratio):
    # Use integer powers of exact rationals, including the right endpoint.
    power = value**64
    n = 1
    while ratio**n < power:
        n += 1
    return n


def invariant_ratio(h, earlier, later, spacing):
    return exp(-h * spacing) * expm1(-h * later) / expm1(-h * earlier)


def fitted_rate(earlier, later, spacing=64):
    if not 0 < earlier < later or spacing <= 0:
        raise ValueError("increasing delays and launches required")
    lo = 0.0
    hi = log(later / earlier) / spacing
    for _ in range(60):
        mid = (lo + hi) / 2
        if invariant_ratio(mid, earlier, later, spacing) > 1:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def panel(start, distance, ratio):
    factors = ratios(start, distance, ratio)
    delays = [64 * log(v) / log(ratio) for v in factors]
    return dict(
        initial_odds=str(start) if start else None,
        displacement=str(distance),
        step_factor=ratio,
        factors=list(map(str, factors)),
        delays=delays,
        bins=[bin_number(v, ratio) for v in factors],
        pair_rates=[
            fitted_rate(a, b) for a, b in zip(delays[:-1], delays[1:], strict=True)
        ],
    )


def report():
    r = F(63, 64)
    return dict(
        scope="Conditional clock comparisons. No second or third measured return is assumed.",
        launch_spacing=64,
        bounded=panel(F(3, 2), F(1, 54), 4),
        nominal_expansion=panel(None, F(1, 27), 2),
        late_interval=panel(F(100), F(1, 2700), 2),
        max_first_ratio=float(r**62 * (1 - r**8) / (1 - r**3)),
        min_second_ratio=float(r**66 * (1 - r**29) / (1 - r**8)),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
