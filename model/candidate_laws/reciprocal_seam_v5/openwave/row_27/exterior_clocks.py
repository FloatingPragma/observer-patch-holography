"""Conditional slopes on a fixed areal band. No clock, source or light calibration is fitted."""

import json
from math import asin, pi, sin, sqrt, tan

U, V, ALPHA = 3 / 4, 7 / 8, pi / 3


def reference(x):
    return 1 - x * x


def k(x):
    return 1 / (x * reference(x))


def prediction():
    """An unperturbed direct ray fixes both endpoints for all comparisons."""
    b = U * sin(ALPHA) / sqrt(reference(U))
    beta = asin(b * sqrt(reference(V)) / V)
    c = 1 + b**2

    def primitives(z):
        s = sqrt(c - b**2 * z**2)
        return asin(b * z / sqrt(c)), z / (c * s), (c / s + s) / b**4

    phi, weight, third = (
        right - left
        for right, left in zip(primitives(1 / U), primitives(1 / V), strict=True)
    )
    common = b**2 * third / weight
    da = tan(ALPHA) * (common - k(U))
    db = tan(beta) * (common - k(V))
    return {
        "reference": {
            "separation": phi,
            "launch": ALPHA,
            "received": beta,
            "spacing_ratio": sqrt(reference(V) / reference(U)),
        },
        "unit_loading_slopes": {
            "release_u": -1 / U**2,
            "release_v": -1 / V**2,
            "log_spacing_ratio": k(U) - k(V),
            "launch": da,
            "received": db,
            "net_turn": db - da,
        },
    }


def receipt():
    return {
        key: {name: round(x, 10) for name, x in entries.items()}
        for key, entries in prediction().items()
    }


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
