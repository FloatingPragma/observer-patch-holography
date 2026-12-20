"""Conditional optical inference on a fixed comoving shell, with a flat control."""

import json
from math import atan, pi
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

from . import acquire, chart, holdout, read

S, B, C = pi / 5, 3 * pi / 5, pi - atan(2) / 2
OUTPUT = Path(__file__).with_suffix(".json")


def distance(angle, rho):
    return 2 * np.arcsin(rho * np.sin(angle / 2))


def milne_factor(theta, u):
    return np.expm1(2 * np.arcsinh(u * np.sin(theta / 2)))


def interval(rho):
    s, b, c = distance(np.array([S, B, C]), rho)
    return float(c - b - s)


def rivals(m):
    angle = m["angle"]
    d = distance(angle, chart.RHO)
    x = 2 * np.sin(angle / 2)
    # Units c=1, time in periods from the first loop sample.
    charts = {
        "inertial": 7 / 16 * milne_factor(angle, 1.5),
        "flat_accelerating": -np.log1p(-0.30 * x / 0.82) / 0.30,
        "static": d / 0.63,
    }
    for k in (0.001, -0.001):
        charts["linear_" + str(k)] = np.expm1(k * d / 0.63) / k
    for key, times in charts.items():
        np.testing.assert_array_equal(1 + np.ceil(times), m["vertex"], err_msg=key)
    r = brentq(interval, 0.5, 1)
    s, b, c = distance(np.array([S, B, C]), r)
    f = milne_factor(np.array([S, B, C]), 1.0)
    v = np.sin(np.array([S, B, C]) / 2)
    return dict(
        surface_bins=int(m["vertex"].size),
        minimum_rho_limit=float(r),
        split=[s, b, c],
        mean_G00_limit=3 * ((b + s) / 4) ** 2,
        clock_bound=4 * (v[0] / v[2]) ** 2 + 2 * f[0],
        milne_at_unit=f.tolist(),
        launch_times={k: t[acquire.PANEL, 12].tolist() for k, t in charts.items()},
        last_short_flight={
            str(k): float((1 + 3 * k) * np.expm1(k * distance(S, chart.RHO) / 0.63) / k)
            for k in (0.001, -0.001)
        },
        flat_earlier_travel=float(
            -np.log1p(-0.30 * np.exp(0.30 * 2) * 2 * np.sin(S / 2) / 0.82) / 0.30
        ),
    )


def compare(data):
    info = next(acquire.load("aperture"))[2][0]
    m = chart.maps(info)
    np.testing.assert_array_equal(info["faces"][8], [0, 12, 14])
    np.testing.assert_array_equal(info["faces"][14], [10, 15, 39])
    np.testing.assert_allclose(
        m["angle"][[25, 23, 10], 12], [S, B, C], rtol=0, atol=1e-14
    )
    np.testing.assert_allclose(
        m["angle"][[68, 25, 23], 39], [S, pi / 2, C], rtol=0, atol=1e-14
    )
    source = data["aperture"]["rows"]

    def pair(seed, e, k):
        return [r[k] for r in source if r["seed"] == seed and r["e"] == e]

    results = []
    for r in data["later"]["rows"] + data["repeat"]["rows"]:
        if r["w"] != 3:
            continue
        for v, k, mid, far in [(12, "local", 23, 10), (39, "other", 25, 23)]:
            if v == 39 and r["seed"] != 202612905:
                continue
            receiver = r[str(v)]
            assert abs(receiver["angle"] - S) < 1e-14
            a, b = pair(r["seed"], mid, k), pair(r["seed"], far, k)
            assert len(a) == len(b) == 2
            usable = [
                receiver["isolated"]
                and min(r["deltas"]) > tol
                and receiver["first"][idx] == 5
                and all(item["first"][idx] == 4 for item in a)
                and all(item["first"][idx] == 6 for item in b)
                for idx, tol in enumerate(read.LEVELS)
            ]
            results.append(
                dict(
                    seed=r["seed"],
                    edge=r["e"],
                    vertex=v,
                    usable=usable,
                    adjacent=receiver["direct"],
                    late_shift=receiver["shifts"][4],
                    medium=[row["first"][0] for row in a],
                    far=[row["first"][0] for row in b],
                )
            )
    return dict(comparisons=results, models=rivals(m))


def pulses():
    changes = []
    for (seed, e, sign), trial in holdout.trials():
        if e == -1:
            base = trial
            m = chart.maps(trial[0])
            continue
        _, close, _, diff = read.match(base, trial, e, sign)
        changes.append(
            dict(
                seed=seed,
                e=e,
                sign=sign,
                writes=len(close),
                changes=diff,
                graph=int(m["graph"][e, 60]),
                round=int(m["seam"][e, 60]),
                **read.reading(close, 60),
            )
        )
    return changes


def report():
    d = compare(json.loads(read.OUT.read_text()))
    d["fresh"] = pulses()
    return d


if __name__ == "__main__":
    d = report()
    OUTPUT.write_text(json.dumps(d, allow_nan=False, indent=2) + "\n")
    print(d["comparisons"])
