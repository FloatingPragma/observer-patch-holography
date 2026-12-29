"""Predict a withheld temporal frequency without assuming the carrier offset."""

from fractions import Fraction as F
import gzip
import json
from math import factorial, isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DECODER = run_path(str(HERE.parents[2] / "openwave/chamber/read.py"))["decode"]
GAIN, T, NORM = 2**23 - 1, F(1, 8192), 1024
# Half a code at each dwell, a fifth-order remainder, and a numerical margin.
METER_ERROR = F(3, 2) / (GAIN * T) + T**4 * NORM**5 / 288 + F(1, 10**6)
PURITY_ERROR = F(1, 2 * GAIN) + F(1, 10**10)
ERROR = METER_ERROR + NORM * PURITY_ERROR


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def times(a, b):
    products = [x * y for x in a for y in b]
    return min(products), max(products)


def divide(a, b):
    assert b[0] * b[1] > 0
    return times(a, (1 / b[1], 1 / b[0]))


def sqrt_bounds(z):
    scale = 10**12
    lo = isqrt(z.numerator * scale**2 // z.denominator)
    return F(lo, scale), F(lo + 1, scale)


def point(z):
    return F(z), F(z)


def slope(a, b):
    xi, yi = a
    xj, yj = b
    return divide(sub(yj, yi), point(xj - xi))


def carrier(a, b, c):
    # If (offset + y)^2 is affine in x, its first and second secants agree.
    left, right = slope(a, b), slope(b, c)
    numer = sub(times(right, add(c[1], b[1])), times(left, add(b[1], a[1])))
    return divide(numer, times(point(2), sub(left, right)))


def predict(a, b, c, held_x):
    offset = carrier(a, b, c)
    omega = add(offset, c[1])
    assert omega[0] > 0
    squared_slope = times(slope(a, c), add(times(point(2), offset), add(a[1], c[1])))
    step = times(point(held_x - c[0]), squared_slope)
    square = add(times(omega, omega), step)
    root = sqrt_bounds(square[0])[0], sqrt_bounds(square[1])[1]
    # Rationalize (sqrt(omega^2 + step) - omega) to reduce interval inflation.
    return add(c[1], divide(step, add(root, omega)))


PI = F(3141592653589793238, 10**18), F(3141592653589793239, 10**18)


def kinetic_shape(n):
    """Enclose 1-cos(n*pi/4096) from the spatial grating alone."""
    limits = []
    for p in PI:
        angle = n * p / 4096
        assert 0 < angle < 2
        value = sum(
            (-1) ** (j + 1) * angle ** (2 * j) / factorial(2 * j) for j in range(1, 11)
        )
        limits.append((value, value + angle**22 / factorial(22)))
    return limits[0][0], limits[1][1]


def local_forecast(first, third):
    # Unknown common frequency zero and hopping scale cancel in this ratio.
    start, stop, held = (kinetic_shape(n) for n in (256, 1280, 1792))
    ratio = divide(sub(held, start), sub(stop, start))
    return add(first[1], times(ratio, sub(third[1], first[1])))


def overlaps(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def decode(book):
    codes = DECODER(book)
    assert len(codes) == 36
    samples = []
    for n, purity, full, half in zip(*[iter(codes)] * 4, strict=True):
        if purity == GAIN:
            mu = F(8 * half - full, 3 * T * GAIN)
            samples.append((F(n, 256) ** 2, (mu - ERROR, mu + ERROR)))
        else:
            assert GAIN // 2 - 2 <= purity <= GAIN // 2 + 2
            samples.append(None)
    assert samples[-1] is None and all(s is not None for s in samples[:-1])
    return samples[:-1]


def audit():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    results = {}
    for label in ("free", "standard"):
        samples = decode(archive["4"][label]["books"]["Ada"])
        for level in ("4", "202"):
            for name in ("Ada", "Bea"):
                assert decode(archive[level][label]["books"][name]) == samples
        assert [s[0] for s in samples] == [
            F(n, 256) ** 2 for n in (32, 64, 96, 128, 256, 768, 1280, 1792)
        ]
        a, b, c, held = samples[-4:]
        forecast = predict(a, b, c, held[0])
        assert overlaps(forecast, held[1]) == (label == "standard")
        inferred = carrier(a, b, c)
        if label == "standard":
            assert inferred[0] <= 512 <= inferred[1]
            for x, observed in samples:
                frequency = sub(sqrt_bounds(512**2 + 5040 * x), point(512))
                assert overlaps(frequency, observed)
        else:
            # At long wavelengths a massive square root matches the calibrated
            # kinetic band's quadratic and quartic coefficients. No c or hbar
            # is inferred for ordinary repair by this comparison.
            for x, observed in samples[:4]:
                argument = add(point(768**2), times(point(768 * x), times(PI, PI)))
                expected = sub(
                    (sqrt_bounds(argument[0])[0], sqrt_bounds(argument[1])[1]),
                    point(768),
                )
                assert overlaps(expected, observed)
        results[label] = dict(offset=inferred, predicted=forecast, observed=held[1])
        if label == "free":
            local = local_forecast(a, c)
            assert overlaps(local, held[1])
            results[label]["local"] = local
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for label, results in audit().items():
        print(label, {k: [round(float(x), 6) for x in v] for k, v in results.items()})
