"""Clock and interval-volume predictions for the two scalar preparations."""

import json
from hashlib import sha256
from math import atanh, log1p, pi
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from . import current_ball as source

OUT = Path(__file__).with_suffix(".json")


def baseline(a):
    """Vacuum duration, four-volume and dV/dτ for a central interval, L=1."""
    if not 0 < a < 1:
        raise ValueError("interior cap")
    return 2 * atanh(a), -4 * pi / 3 * (log1p(-a * a) + a * a), 4 * pi * a**3 / 3


def direct(x, y, f):
    """Independent integral, first variation at fixed cuts then fixed duration."""
    if not 0 < x < y < 1:
        raise ValueError("need two positive cuts below one")
    m = (x + y) / 2
    _, _, slope = baseline((y - x) / (y + x))
    dtime = -quad(lambda u: f(u) / u**2, x, y)[0]
    dvol = (
        -16
        * pi
        / 3
        * quad(lambda u: min(u - x, y - u) ** 3 * f(u) / u**5, x, y, points=[m])[0]
    )
    return dtime, dvol, dvol - slope * dtime


def offsets(a, tips, alpha):
    """Three consecutive gaps on C. The last has the supplied cap as its diamond."""
    x, y = tips
    q = y / x
    starts = x / q ** np.arange(2, -1, -1)
    radius = starts * (q - 1) / 2
    matter = source.LIMIT * radius**4
    data = np.array(
        [
            direct(u, u * q, lambda m: alpha * m**5 + 0.013 + 0.007 * m)[2]
            for u in starts
        ]
    )
    data += 0.004
    first = (data[1] - data[0]) / (matter[1] - matter[0])
    if (
        abs(first - a * a / 3) > 1e-11
        or abs(data[0] + first * (matter[2] - matter[0]) - data[2]) > 1e-12
    ):
        raise ValueError("common offset or held response")
    return dict(
        tips=[*starts.tolist(), y],
        calibration_difference=float(data[1] - data[0]),
        held_difference=float(data[2] - data[0]),
        predicted_ratio=1 + q**4,
    )


def panel(a, cap):
    x, y = cap["tips"]
    tau, v, slope = baseline(a)
    # Unit η only for a sensitivity forecast. Store η times the response.
    alpha = pi / 15
    time, volume, matched = direct(x, y, lambda u: alpha * u**5)
    blind = direct(x, y, lambda u: u**3.5)[2]
    target = a * a * cap["static_stress"] / 3
    if not (volume < 0 < matched and blind < 0 and abs(matched - target) < 1e-13):
        raise ValueError("sign or normalization")
    return dict(
        tau=tau,
        volume=v,
        slope=slope,
        entropy=cap["static_stress"],
        eta_dtime=time,
        eta_dvolume=volume,
        eta_fixed_time=matched,
        eta_fraction=matched / v,
        common_relative_budget=matched / (2 * (v + slope * tau)),
        power_7_over_2=blind,
        offset_control=offsets(a, (x, y), alpha),
    )


def report():
    raw = source.OUT.read_bytes()
    data = json.loads(raw)
    return dict(
        scope="Linear response of a spatially homogeneous conformal ruler. L=1.",
        current_ball_sha256=sha256(raw).hexdigest(),
        calibrated_v4_volume_response=None,
        eta=None,
        caps={name: panel(float(name), cap) for name, cap in data["caps"].items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
