"""A band mean from two local interval contrasts. No derivative in radius."""

from math import atanh, fsum, log, log1p
from pathlib import Path
import json

OUT = Path(__file__).with_suffix(".json")
BANDS = ((0.20, 0.25), (0.25, 0.325), (0.325, 0.40), (0.40, 0.50))
SPACING = 0.01


def readouts(L, M, T, step):
    """Pairs of minus and plus spacings. Only the source dial is differenced."""

    def slope(pair):
        return log(pair[1] / pair[0]) / (2 * step)

    return slope(M) - slope(L), slope(T)


def weight(u, x, z, delay):
    b = (atanh(x) - atanh(u)) * delay
    return 2 * x * z - (1 - 3 * x * x) * b


def estimate(u, v, endpoint, average):
    z, delay = endpoint
    b = (atanh(v) - atanh(u)) * delay
    return (1 - v * v) * (z + 2 * v * b) + 2 * (v - u) * average


def error(u, v, ez, eb, emean):
    assert 0 < u < v <= 0.5
    return (1 - v * v) * (ez + 2 * v * eb) + 2 * (v - u) * (
        2 * v * ez + (1 - 3 * u * u) * eb + emean
    )


def contrast(u, x, kind):
    """Synthetic redshift and half-trip slopes integrated on the control metrics."""
    if kind == "unchanged":
        return 0.0, 0.0
    if kind == "same_returns":
        return x - u, 0.0

    def w(r):
        return 1 / (r * (1 - r * r))

    def primitive(r):
        return 2 * log(r) - log1p(-r * r) + 1 / (1 - r * r)

    def correction(r):
        return 0.5 * atanh(r) ** 2 - log(r) + 0.5 * log1p(-r * r)

    length = atanh(x) - atanh(u)
    z = w(u) - w(x)
    b = primitive(x) - primitive(u) - w(u) * length
    if kind == "reversed":
        z -= 2 * (length - 1 / x + 1 / u)
        b += 2 * (correction(x) - correction(u) - (atanh(u) - 1 / u) * length)
    elif kind != "unit":
        raise ValueError(kind)
    return z, b / length


def run(u, v, kind, n):
    def sample(j):
        r = u + (v - u) * (j + 0.5) / n
        return weight(u, r, *contrast(u, r, kind))

    avg = fsum(map(sample, range(n))) / n
    pair = contrast(u, v, kind)
    total = estimate(u, v, pair, avg)
    return dict(
        z=pair[0],
        half_trip_slope=pair[1],
        relay_mean=avg,
        integral=total,
        normalized=total / (1 / u - 1 / v),
    )


def report():
    rows = []
    for u, v in BANDS:
        duration = 2 * (atanh(v) - atanh(u)) + SPACING
        assert duration < 0.28
        readings = {
            kind: run(u, v, kind, 256)
            for kind in ("unchanged", "unit", "reversed", "same_returns")
        }
        rows.append(dict(u=u, v=v, blank_window=duration, controls=readings))
    return dict(
        scope="Stationary spherical comparison metrics in unit horizon lengths. No measured v4 gravitational response.",
        temporal_spacing_in_reference_chart=SPACING,
        midpoint_samples=256,
        bands=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
