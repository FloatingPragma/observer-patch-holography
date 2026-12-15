"""A compact temporal Maxwell comparison on the prepared effective sky."""

import json
from math import e, pi, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.special import spherical_jn

OUT = Path(__file__).with_suffix(".json")
BANDS = ((1, 2), (2, 3))
ANGULAR_MEAN = 15 / 16
DIAL = 1 / 8


def window(x):
    """Fourier multiplier of the normalized quartic time window."""
    return 15 * spherical_jn(2, abs(x)) / x**2 if x else 1.0


def amplitude(band, width):
    lo, hi = band
    integral = quad(lambda k: k**2 * window(k * width), lo, hi)[0]
    return ANGULAR_MEAN * integral / (4 * pi * sqrt(hi**2 - lo**2))


def variance(width):
    return 25 / (8 * pi**2 * width**4)


def hit(ga, gb, width, t, coherent=True):
    """Real Weyl hit including the untouched modes and the diagonal pair term."""
    gain = sqrt(2 / variance(width))
    a, b = gain * ga, gain * gb
    both = (1 - a**2) * (1 - b**2)
    cross = -2 * t * a * b if coherent else 0
    return (1 + (1 + cross + t**2 * both) / (e * (1 + t**2))) / 2


def read(width):
    a, b = (amplitude(band, width) for band in BANDS)
    gain = sqrt(2 / variance(width))

    def hits(r):
        return [hit(a, r * b, width, t) for t in (-DIAL, DIAL)]

    electric = hits(1)
    slope = (electric[0] - electric[1]) * e * (1 + DIAL**2) / (DIAL * gain**2)
    return {
        "half_width": width,
        "lambda": round(gain, 12),
        "E_y": [round(x, 14) for x in electric],
        "B_minus_x": {
            key: [round(x, 14) for x in hits(r)]
            for key, r in (("crossed", 0), ("parallel", 1), ("opposite", -1))
        },
        "dephased_E_y": round(hit(a, b, width, DIAL, False), 14),
        "crossed_slope_from_hits": round(slope, 12),
        "fractional_window_bound": round(13 * width**2 / 14, 12),
    }


def report():
    a, b = (amplitude(band, 0) for band in BANDS)
    return {
        "domain": "prepared Maxwell comparison in the effective sky, c = hbar = 1",
        "bands": BANDS,
        "dial_order": [-DIAL, DIAL],
        "crossed_point_slope": round(2 * a * b, 12),
        "reports": [read(w) for w in (1 / 4, 1 / 8, 1 / 16)],
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
