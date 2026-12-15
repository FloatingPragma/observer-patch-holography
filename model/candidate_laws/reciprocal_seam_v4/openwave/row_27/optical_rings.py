"""The observer inversion takes only launch radius, incidence sines and azimuths."""

import json
from math import atanh, sinh, sqrt
from pathlib import Path

from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")
BANDS = ((0.20, 0.25), (0.40, 0.50))
BINS = 64
SINE_ERROR = 1e-5
AZIMUTH_ERROR = 1e-7


def controls(u, v, tilt):
    """Direct flights on synthetic stationary bands sharing total radial time."""
    y = atanh(u)
    width = atanh(v) - y
    b = sinh(y) / 2

    def fly(sine, a, d):
        def integrand(x):
            weight = 1 + tilt * (2 * x / width - 1)
            R = sinh(y + x)
            cos = sqrt(1 - (sine * sinh(y) / R) ** 2)
            return weight / cos * (sine * sinh(y) / R**2 if a else 1)

        return quad(integrand, 0, d, epsabs=1e-12)[0]

    screen = []
    for j in range(BINS + 1):
        d = width * j / BINS
        screen.append([round(b / sinh(y + d), 10), round(fly(0.5, True, d), 10)])
    t = fly(1 / 3, False, width)
    return dict(
        tilt=tilt,
        screen=screen,
        prediction=bounds(u, screen),
        actual=dict(
            landing=fly(1 / 3, True, width),
            radial=fly(0, False, width),
            excess=t - width,
        ),
        outbound=fly(0.5, False, width),
        held_round=2 * t,
    )


def bounds(u, screen):
    """Interval sums. Assume outward travel with nonincreasing incidence sine."""
    b = u / (2 * sqrt(1 - u * u))
    k = 2 / 3
    out = dict(landing=[0.0, 0.0], radial=[0.0, 0.0], excess=[0.0, 0.0])
    for (si, pi), (sj, pj) in zip(screen, screen[1:]):
        low, high = sj - SINE_ERROR, si + SINE_ERROR
        if not 0 < low <= high < 1:
            raise ValueError("sine interval")
        for j, (a, z) in enumerate(((high, low), (low, high))):
            arc = pj - pi + (2 * j - 1) * 2 * AZIMUTH_ERROR
            if arc < 0:
                raise ValueError("azimuth order unresolved")
            numerator = sqrt(1 - a * a)
            cos = sqrt(1 - (k * z) ** 2)
            out["landing"][j] += arc * k * numerator / cos
            out["radial"][j] += arc * b * numerator / a**2
            out["excess"][j] += arc * b * k * k * numerator / (cos * (1 + cos))
    return out


def report():
    return dict(
        scope="Stationary metric controls only. No supplied v4 ring bearings.",
        launch=0.5,
        held=1 / 3,
        sine_error=SINE_ERROR,
        azimuth_error=AZIMUTH_ERROR,
        bands=[
            dict(radii=[u, v], controls=[controls(u, v, t) for t in (-0.2, 0.2)])
            for u, v in BANDS
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
