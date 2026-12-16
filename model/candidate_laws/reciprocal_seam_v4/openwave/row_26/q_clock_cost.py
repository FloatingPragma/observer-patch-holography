"""Minimum oscillator cost of the first two or three AB pulse responses."""

import json
from fractions import Fraction as F
from math import comb
from pathlib import Path

from . import q_load, q_shape

OUT = Path(__file__).with_suffix(".json")


def coefficient(n):
    return F(1, (2 * n + 1) * comb(2 * n, n))


def bounds(k, degree, order=18):
    """Return a lower polynomial in x=2−2cos(ω), applied to the lag sums."""
    a, b, c = k
    m = 2 * a - b
    n = 5 * a - 4 * b + c
    if a <= 0 or m <= 0 or (degree == 2 and n * a <= m**2):
        raise ValueError("Use a positive first moment and a resolved spread")
    if degree == 1:
        node = m / a
    elif degree == 2:
        node = n / m
    else:
        raise ValueError("Use two or three responses")
    if not 0 < node < 2 or order < 2:
        raise ValueError("Outside the calibrated interpolation domain")
    terms = [coefficient(j) * node**j for j in range(order + 1)]
    f = sum(terms)
    derivative = sum(j * t for j, t in enumerate(terms)) / node
    if degree == 1:
        v, w, z = f - derivative * node, derivative, F()
    else:
        z = (derivative * node - (f - 1)) / node**2
        v, w = F(1), derivative - 2 * node * z
    assert min(v, w, z) >= 0
    lag = (v + 2 * w + 5 * z, -w - 4 * z, z)
    lo = sum(x * y for x, y in zip(lag, k, strict=True))
    share = F(1) if degree == 1 else m**2 / (a * n)
    assert lo == a * (1 - share + share * f)
    remainder = (
        a * share * coefficient(order + 1) * node ** (order + 1) / (1 - node / 4)
    )
    return {
        "node": node,
        "share": share,
        "polynomial": [v, w, z],
        "lag_weights": list(lag),
        "minimum": [lo, lo + remainder],
    }


def cost_budget(interval, eps):
    """Known phase and g. Absolute error eps per signed mean and per hop or odd."""
    if not 0 <= eps <= F(1, 1000):
        raise ValueError("Error exceeds this test's design range")
    lower = interval["minimum"][0] - 6 * eps * sum(map(abs, interval["lag_weights"]))
    # At baseline P=.5, |.5-O|=0. At gain P>.49 and |.5-O|<.071.
    d_error = (
        F(11, 14) * eps * (1 / (F(1, 2) - eps) + (1 + F(71, 490)) / (F(49, 100) - eps))
    )
    return {
        "cost_lower": lower,
        "detuning_error": d_error,
        "extra_half_difference": lower / 81 - F(1, 9) - d_error,
    }


def report():
    load = q_load.report()
    shape = q_shape.report()
    assert load["manifest"] == shape["manifest"]
    assert list(load["links"]["AB"]) == shape["contact"]
    assert load["phase"] == F(1, 6)
    k = [r / load["phase"] for r in load["half_differences"]["AB"]["AB"]]
    settings = shape["settings"]
    d = {label: settings[label]["records"]["AD"] for label in ("base", "gain")}
    assert d["gain"]["hop"] > 0.49 and abs(0.5 - d["gain"]["odd"]) < 0.071
    assert abs(d["gain"]["detuning"] - d["base"]["detuning"] - 1 / 9) < 1e-13
    two, three = bounds(k, 1), bounds(k, 2)
    third = k[1] ** 2 / k[0] - k[0]
    return {
        "manifest": shape["manifest"],
        "contact": shape["contact"],
        "lag": k,
        "one_mode_third": third,
        "excess": k[2] - third,
        "two": two,
        "three": three,
        "detunings": d,
        "nominal": cost_budget(three, F()),
        "error_0.001": cost_budget(three, F(1, 1000)),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), default=str, indent=2) + "\n")
