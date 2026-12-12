"""Finite projections of the unsorted active population, direct paths only."""

from cmath import exp
from math import acos, cos, sin, sqrt, pi

N = 2036
LINES = (-3, -1, 0, 2)


def mixed(n, t, retained):
    theta = acos(2 / 3)
    s = sin(n * theta) / sin(theta)
    v = exp(-(1 - cos(n * theta)) / (108 * sqrt(5)))

    def signal(arm, u, loops):
        b = (-2 / 3, 0, 0)[arm]
        z = (1 / 3, 0, 1 / 3)[arm]
        return v * exp(-1j * ((b + u) * n + (z - u + 2 * loops) * s) / 108)

    total = 0j
    for arm, x in enumerate((-1, 0, 1)):
        service = 1 / 6 + t * x
        clean = signal(arm, 0, 0)
        reference = (11 * clean + signal(arm, 0, -3)) / 12 if retained else clean
        total += (
            service * (clean + signal(arm, 1, 0)) / 2 + (1 / 3 - service) * reference
        )
    return total


def readings():
    assert pi * abs(N - 648 * pi) / (2 * N) < 0.0002
    assert 25 / (6 * 108 * sqrt(5)) + 0.0002 < 0.018
    result = []
    for retained in (False, True):
        for t in (-0.05, 0, 0.05):
            records = [mixed(n, t, retained) for n in range(N)]
            expected = [1 / 6 + t / 2, 1 / 12 - t / 2, 1 / 2 - t / 2, 1 / 4 + t / 2]
            actual = [
                sum(z * exp(-1j * n * k / 324) for n, z in enumerate(records)) / N
                for k in LINES
            ]
            assert all(
                abs(a - b) < 0.018 for a, b in zip(expected, actual, strict=True)
            )
            result.append(
                dict(
                    reference="retained" if retained else "parked",
                    t=t,
                    ideal=[round(z, 8) for z in expected],
                    coefficients=[[round(z.real, 8), round(z.imag, 8)] for z in actual],
                )
            )
    return dict(length=N, frequencies_in_324ths=list(LINES), windows=result)
