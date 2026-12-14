"""A stationary two-face signal invisible to the mean and covariance."""

from math import erf, log, sqrt
import json
from pathlib import Path

import numpy as np

from . import fixed as f, pair_region as pr

OUT = Path(__file__).with_suffix(".json")


def positive(mu):
    return (1 + erf(mu / sqrt(2))) / 2


def entropy(m):
    return (m + 0.5) * log(m + 0.5) - (m - 0.5) * log(m - 0.5)


def mixture(d, jump, weights, cal):
    v = d * (1 - d)
    raw = np.outer(jump, jump) * v
    vacuum = np.diag([cal["x"], cal["y"]])
    width = sqrt(np.linalg.det(vacuum + raw))
    sd = np.sqrt(np.diag(vacuum))
    low, high = ([positive(k * z) for z in jump / sd] for k in [-d, 1 - d])
    signal = [(1 - d) * a + d * b for a, b in zip(low, high, strict=True)]
    return dict(
        tip=d,
        excess_covariance=raw.tolist(),
        slope=float(weights @ np.diag(raw)),
        sign_given_tip_0=low,
        sign_given_tip_1=high,
        sign=signal,
        entropy_gain_lower_flux=2 * v * (low[1] - high[1]) ** 2,
        entropy_gain_upper=entropy(width) - entropy(cal["symplectic"]),
    )


def read():
    chart, link, _, source = f.sphere_input.build(False)
    ref = json.loads(OUT.with_name("fixed.json").read_text())
    assert source == ref["source"] and ref["reference"] == 0
    a = chart.index[link]
    geom, _ = f.sf.coordinates(chart, a)
    rows, weights, cal = pr.reader(geom, pr.PAIR)
    jump = rows @ geom["transform"][0, :, -1]
    assert abs(jump[2]) < 1e-12 and abs(jump[1] + 1 / 6) < 1e-12
    arms = []
    h, _ = f.contact(ref["reference"])
    for ray, item in zip(
        np.linalg.eigh(h)[1].T, ref["stationary"]["modes"], strict=True
    ):
        p = float(ray[1] ** 2)
        assert abs(item["tip"] - p) < 1e-12
        arms.append(mixture(p, jump[:2], weights, cal))
    lower, upper = arms
    assert abs(lower["tip"] + upper["tip"] - 1) < 1e-12
    gap = lower["sign"][1] - upper["sign"][1]
    assert gap > 6.39e-6
    # Control with the reference at the exchange-symmetric point.
    rays = np.linalg.eigh(f.contact(-f.J / 2)[0])[1]
    assert np.max(abs(rays[1] ** 2 - 0.5)) < 1e-12
    return dict(
        source=source,
        columns=["Q", "residual_flux"],
        jump=jump[:2].tolist(),
        calibration=cal,
        arms=arms,
        balanced=mixture(0.5, jump[:2], weights, cal),
        mixing_branches_gain_lower_flux=gap**2 / 2,
    )


def rounded(obj):
    if isinstance(obj, dict):
        return {k: rounded(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [rounded(v) for v in obj]
    return round(float(obj), 14) if isinstance(obj, float) else obj


if __name__ == "__main__":
    print(json.dumps(rounded(read()), indent=2, allow_nan=False))
