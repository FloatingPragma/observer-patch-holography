"""Compare the measured recoil contrasts with a common triple of optical bearings."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import isqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
READ = runpy.run_path(str(HERE / "read.py"))
MASSES = tuple(map(F, ("0.51099895069", "105.6583755", "1776.93")))
ERRORS = tuple(map(F, ("0.00000000016", "0.0000023", "0.09")))


def reduced(x, y):
    return x * y / (x + y)


def root_bounds(x):
    scale = 10**18
    lower = isqrt((x.numerator * scale**2) // x.denominator)
    assert lower**2 <= x * scale**2 < (lower + 1) ** 2
    return F(lower, scale), F(lower + 1, scale)


def rho_bounds(masses):
    e, m, t = masses
    heavy_pair = reduced(m, t)
    roots = [root_bounds(reduced(e, h) / heavy_pair) for h in (m, t)]
    return tuple(sum(bounds) ** 2 for bounds in zip(*roots, strict=True))


def coefficients(i, j):
    return {(i, i): 1, (j, j): 1, (i, j): -1, (j, i): -1}


def check():
    observed = READ["check_knobs"](READ["load"](HERE / "books.json.gz"))
    ports = READ["PORTS"]
    baseline = {(i, j): observed[0, i, j] for i in ports for j in ports}
    d, loop = READ["contrasts"](baseline)
    assert set(d.values()) == {2} and loop == 0
    central = rho_bounds(MASSES)
    e, m, t = MASSES
    de, dm, dt = ERRORS
    # Each squared root argument increases in e and decreases in m and t
    # throughout this rectangle, where e < m < t.
    low = rho_bounds((e - de, m + dm, t + dt))[0]
    high = rho_bounds((e + de, m - dm, t - dt))[1]
    assert F("0.0204432688643") < low < central[0] <= central[1] < high
    assert high < F("0.0204433856429")
    for light, mu, tau in permutations(ports):
        for other in (mu, tau):
            weights = Counter(coefficients(mu, tau))
            weights.subtract(
                {key: high * val for key, val in coefficients(light, other).items()}
            )
            gap = sum(v * baseline[k] for k, v in weights.items())
            norm = sum(map(abs, weights.values()))
            assert gap == 2 * (1 - high) and norm == 4 + 2 * high
    error_floor = (1 - high) / (2 + high)
    assert error_floor > F("0.4848225994")

    # Positive calibration control with three distinct rational unit directions.
    # Align the electron with the x-axis and take opposite signs of y for the others.
    directions = ((F(1), F(0)), (F(399, 401), F(40, 401)), (F(399, 401), F(-40, 401)))
    assert all(x * x + y * y == 1 for x, y in directions)
    example = {}
    for i, (x, y) in enumerate(directions):
        for j, (u, v) in enumerate(directions):
            example[i, j] = 1 + i + 2 * j + (1 + x * u + y * v) / MASSES[j]

    def contrast(i, j):
        return sum(example[k] * v for k, v in coefficients(i, j).items())

    ratio = contrast(1, 2) / max(contrast(0, 1), contrast(0, 2))
    assert F("0.020") < ratio < central[0]
    print(f"Flat measured contrasts {tuple(d.values())} on the original mounting.")
    print(
        f"Lepton ceiling {float(central[0]):.10f}; quoted mass box < {float(high):.10f}."
    )
    print(
        f"One of nine prices must change by more than {float(error_floor):.9f} grants (rounded)."
    )
    print(f"Calibration control with common unit bearings: {float(ratio):.9f}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
