"""Test a positive spherical energy response on the same Level 3 registers."""

import json
from hashlib import sha256
from math import atan, pi
from pathlib import Path

import numpy as np

from . import cap_mix


def bound(slopes, left, right):
    """Minimax absolute error forced by the growth of S/tan(a/2)."""
    r0, r1 = np.tan(left / 2), np.tan(right / 2)
    # General positive-source lower bound with any one common gain.
    floor = (slopes[:, None] * r0 - slopes * r1[:, None]) / (r0 + r1[:, None])
    i, j = np.unravel_index(np.triu(floor, 1).argmax(), floor.shape)
    minimum = float(floor[i, j])
    # Exhibit an attaining point response for these data. Closed intervals
    # include a limiting endpoint where a further face would enter.
    h = (slopes[i] + slopes[j]) / (r1[i] + r0[j])
    choose = np.clip(slopes / h, r0, r1)
    correction = h * choose - slopes
    assert abs(abs(correction).max() - minimum) < 1e-11
    # For relative errors the extrema of the recalibrated ratios agree
    # when eps = (max_lower-min_upper)/(max_lower+min_upper).
    a, b = max(slopes / r1), min(slopes / r0)
    assert (slopes / r1).argmax() < (slopes / r0).argmin()
    eps = (a - b) / (a + b)
    m = (1 - eps) * a
    rel = m * np.clip(slopes / m, r0, r1) / slopes - 1
    assert abs(abs(rel).max() - eps) < 1e-11
    return dict(
        pair=[int(i), int(j)],
        minimum_absolute=minimum,
        minimum_relative=float(eps),
        central_product=float(h),
        central_angles=(2 * np.arctan(choose)).tolist(),
        central_corrections=correction.tolist(),
    )


def read():
    raw = Path(cap_mix.__file__).with_suffix(".json").read_bytes()
    record = json.loads(raw)
    src, out, distances, *_ = cap_mix.chart_data()
    assert src["manifest_sha256"] == record["source"]["manifest_sha256"]
    rows = record["caps"][1:]
    limits, area = [], []
    for row in rows:
        ids = np.array(row["faces"])
        chosen = distances < row["angle"]
        assert np.array_equal(ids, np.flatnonzero(chosen))
        assert {40, 41} <= set(ids) and row["central_slope"] < 1e-22
        limits.append([float(distances[chosen].max()), float(distances[~chosen].min())])
        area.append(2 * float(out["area"][ids].sum() / out["area"].sum()))
    left, right = np.array(limits).T
    nominal = np.array([r["angle"] for r in rows])
    slopes = np.array([r["entropy_slope"] for r in rows])
    K = 2 * pi * record["R_over_c"]
    x = 1 - np.cos(nominal)
    y = np.sin(nominal) * slopes / K
    inferred = np.diff(y) / np.diff(x)
    floor = bound(slopes, left, right)
    gain = K * record["global_energy_slope"]
    assert floor["central_product"] < gain
    eta = 1e-7
    lo = (slopes[0] - eta) / np.tan((right[0] + eta) / 2)
    hi = (slopes[-1] + eta) / np.tan((left[-1] - eta) / 2)
    return dict(
        manifest_sha256=src["manifest_sha256"],
        input_sha256=sha256(raw).hexdigest(),
        nominal=nominal.tolist(),
        windows=limits,
        slopes=slopes.tolist(),
        shell_prices=inferred.tolist(),
        sharp=bound(slopes, nominal, nominal),
        flexible=floor,
        area_equivalent_angles=np.arccos(1 - np.array(area)).tolist(),
        assigned_gain_times_energy=gain,
        central_fraction_at_gain=floor["central_product"] / gain,
        central_angles_for_full_energy=[2 * atan(s / gain) for s in slopes],
        guarded_ratio=[float(lo), float(hi)],
        tolerance=eta,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
