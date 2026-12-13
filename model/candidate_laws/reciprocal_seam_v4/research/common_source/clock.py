"""Use only Level 1 transfer and parity to predict the known Level 3 clock test."""

from math import cos, hypot, sin, sqrt

import numpy as np

from ..free_records.box import cli
from ..scale import test_scale as bridge
from ...source import check_chart
from .price import calibrate


def predict(g, unit):
    # Lower and upper on the old link: (-2,1) and, after writing, (-1,2).
    d = 3 * unit / 2
    w = hypot(g, d)
    c = cos(2 * w)
    z = g * d / w**2
    excess = 3 * z * (g / w) ** 2
    gains = []
    for rate in bridge.RATES:
        r = 1 / (1 + rate)
        a = r * np.exp(2j * w)
        # Finite geometric sum. Include the complete tail at the deadline.
        phi = (1 - r) * (1 - a**bridge.HORIZON) / (1 - a) + a**bridge.HORIZON
        gains.append(float(1 + excess * (1 - phi.real)))
    return dict(
        jumps=[(g * sin(n * w) / w) ** 2 for n in (1, 2, 3)],
        angle=2 * w,
        stationary_imbalance=z,
        excess=excess,
        half=sqrt(2 - 2 * c),
        gains=gains,
    )


def read(mounted=False):
    c = check_chart(mounted)
    meter = calibrate()
    expected = predict(meter["g"], meter["unit"])
    direct = bridge.run(mounted)
    actual = {
        k: float(direct[k]) for k in ("angle", "stationary_imbalance", "excess", "half")
    }
    actual["gains"] = [row[1] for row in direct["rows"]]
    actual["jumps"] = direct["jumps"]
    for key in expected:
        np.testing.assert_allclose(actual[key], expected[key], atol=2e-12, rtol=0)
    return dict(
        level1=c["manifest_sha256"],
        level3=bridge.pilot.HASH,
        rates=list(bridge.RATES),
        predicted=expected,
        measured=actual,
        no_detuning=predict(meter["g"], 0),
    )


if __name__ == "__main__":
    cli(read, __file__)
