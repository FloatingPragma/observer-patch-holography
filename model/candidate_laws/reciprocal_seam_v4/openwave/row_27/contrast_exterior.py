"""Conditional exterior predictions for a source contrast, allowing a common vacuum term."""

from fractions import Fraction as F
import json
from math import comb, isqrt
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
GAIN = F(".13545")
UNIT = 10**10


def z2(h, vac):
    return (1 - h / 2 - 4 * vac) / (1 - h - vac)


def phi(h, vac, n=4096):
    """Enclose the azimuth by monotone rectangles on u in [1/2,1]."""
    assert 0 <= h <= F(1, 4) and 0 <= vac < F(1, 7)

    def sample(i):
        u = F(n + i, 2 * n)
        den = 1 - u * u / 4 - h * (1 - u**3 / 4) - 3 * vac / 4
        assert den > 0
        return isqrt(UNIT**2 // (4 * den))

    values = [sample(i) for i in range(n + 1)]
    assert all(a <= b for a, b in zip(values, values[1:]))
    return [
        str(F(sum(values[:-1]), 2 * n * UNIT)),
        str(F(sum(values[1:]) + n, 2 * n * UNIT)),
    ]


def widths(error_z2, error_phi):
    """Diameter allowances for h and lambda from pairwise reading tolerances."""
    assert error_z2 >= 0 and error_phi >= 0
    dh = (error_phi + F(".381") * F(8, 17) * error_z2) / GAIN
    dl = F(8, 17) * (error_z2 + F("1.357") * dh)
    return [str(dh), str(dl)]


def read():
    # Keep six positive terms of the integrated inverse square root.
    bound = (
        sum(
            F(comb(2 * j, j), 4**j)
            * (F(1, 2) ** (2 * j + 1) - F(1, 4) ** (2 * j + 1))
            / (2 * j + 1)
            for j in range(6)
        )
        / 2
    )
    assert bound > GAIN
    assert F(3, 32) ** 2 < F(".381") ** 2 * F(11, 28) ** 3
    assert F(28, 17) ** 2 / 2 < F("1.357")
    a, b, vac = F(".010"), F(".011"), F(".001")
    fit = (1 - z2(a, vac) + (z2(a, vac) - F(1, 2)) * b) / (4 - z2(a, vac))
    assert vac < fit and z2(b, fit) == z2(a, vac)
    assert z2(b, vac) - z2(a, vac) == (1 - 7 * vac) * (b - a) / (
        2 * (1 - a - vac) * (1 - b - vac)
    )

    def row(h, v):
        return dict(
            h=str(h),
            vacuum=str(v),
            Z=str(z2(h, v)),
            phi=phi(h, v),
            qj=[str(h / (2 * x * x) - v * x) for x in (1, 2)],
        )

    ref, trial, rival = row(a, vac), row(b, vac), row(b, fit)
    return dict(
        lower_angle_per_h=str(GAIN),
        reading_pair_tolerance="1/1000000",
        parameter_diameters=widths(F(1, 10**6), F(1, 10**6)),
        controls=dict(reference=ref, changed=trial, clock_matched=rival),
        calibrated_v4_exterior=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
