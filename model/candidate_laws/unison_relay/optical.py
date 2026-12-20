"""Conditional compactness thresholds for the two reciprocal dependencies."""

import json
from math import asinh, sqrt, log

from scipy.optimize import brentq

from . import acquire, signal_pair


def lower_time(radius, chord, compactness):
    if not (radius > 0 and 0 < chord <= 2 and 0 <= compactness < 1):
        raise ValueError("invalid static ball")
    if compactness == 0:
        return radius * chord
    b = sqrt(compactness / (1 - compactness))
    return 2 * radius * asinh(b * chord / 2) / b


def threshold(radius, chord, legs, budget):
    def gap(x):
        return legs * lower_time(radius, chord, x) - budget

    flat = gap(0) + budget
    out = dict(
        periods=flat,
        minimum_peak_lapse=max(1.0, flat / budget),
        radial_nec=max(0.0, 1 - (budget / flat) ** 2),
    )
    if flat <= budget:
        return dict(**out, density_ordered=0.0)
    c = brentq(gap, 0.0, 1 - 1e-14, xtol=1.0e-15)
    if not gap(c - 1e-10) > 0 > gap(c + 1e-10):
        raise ArithmeticError("missing bracket")
    return dict(**out, density_ordered=c, bracket=[c - 1e-10, c + 1e-10])


def report():
    r = json.loads((acquire.HERE / "ruler.json").read_bytes())
    check = signal_pair.report()
    if r["controls"] != check["receipt"]:
        raise ValueError("different histories")
    radius = r["radius_floor"]
    result = {}
    for name, m in (("direct", 1), ("via_19", 2)):
        d = check["chart"][name] / m
        if abs(d * radius * m - r["routes"][name]["periods"]) > 1e-10:
            raise ValueError("wrong length")
        result[name] = {str(k): threshold(radius, d, m, k) for k in (1, 2)}
        result[name]["static_log_gain"] = log(d * radius * m)
    return dict(radius=radius, limits=result)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
