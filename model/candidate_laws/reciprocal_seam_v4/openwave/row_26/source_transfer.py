"""Three timing contrasts at one sender. Separate conditional targets and controls."""

from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from . import codata_area, tip_gradient as tip

r = tip.r
OUT = Path(__file__).with_suffix(".json")
SHOTS = "13X"
CHECK = "Y"
V = 0.6
NODES, WEIGHTS = np.polynomial.legendre.leggauss(8)


def read(n, means):
    """The same unknown additive shift is allowed on all measured means."""
    w = {i: 6 * means[i] - 2 * n[i] for i in SHOTS}
    ly = w["3"] - w["X"]
    l1 = ly + n["1"] - n["6"] / 2 + n["5"] - n["3"] - n["Y"] + n["X"] / 2
    l3 = l1 + w["3"] - w["1"]
    drift = (w["1"] - l1) / 6
    gradient = np.array([-ly, -l1, -l3])
    lap = float(r.TWO @ ([n[k] for k in r.STATIONS] + [n["1"] - l1, n["3"] - l3]))
    fall = {
        k: float((gradient @ r.POINTS[k] - 2 * n[k]) / sqrt(r.square("2" + k)))
        for k in r.STATIONS
    }
    return dict(
        lap=lap,
        drift=drift,
        gradient=gradient.tolist(),
        radial_release=fall,
        held=(ly + 2 * n[CHECK]) / 6 + drift,
    )


def flight(case, linear, i, step, fraction=1.0, energy_drift=0.07):
    """Controlled clocks only. Integrate a timelike flight in optical arclength."""
    path = "2" + i
    length = sqrt(r.square(path) + step * case["echo"][path])
    t = fraction * (NODES + 1) / 2
    slope = linear @ r.POINTS[i]
    lapse = np.exp(step * t * (slope + t * (case["clocks"][i] - slope)))
    energy = np.exp(energy_drift * step) / sqrt(1 - V**2)
    speed = np.sqrt(1 - (lapse / energy) ** 2)
    timer = 1 / speed
    # Also transport a clock with an arm-dependent change of speed history.
    varied = V + step * (0.4 * t - 0.1 * (SHOTS + CHECK).index(i))
    proper = lapse * np.sqrt(1 - varied**2) / varied
    return (
        fraction
        * length
        * np.array(
            [
                1,
                1 + WEIGHTS @ timer / 2,
                1 + WEIGHTS @ (1 / varied) / 2,
                np.exp(-0.03 * step) * (WEIGHTS @ proper) / 2,
            ]
        )
    )


def ping(case, linear, i, step, fraction):
    """One fixed send time. Solve where a prompt light tag meets the flight."""
    send = fraction * (1 / V - 1) * sqrt(r.square("2" + i))

    def clocks(x):
        return flight(case, linear, i, step, x, {"1": 0.13, "3": -0.17}[i])[:2]

    def residual(x):
        length, reply = clocks(x)
        return reply - 2 * length - send

    _, back = clocks(brentq(residual, 0, 1))
    full, final = clocks(1)
    return (final / full - 1) * (back - send) / (back + send)


def split(linear, case, clocks, fraction=0.25):
    out = {}
    h = 1e-5
    for i in "13":
        lo, hi = (ping(case, linear, i, a, fraction) for a in (-h, h))
        contrast = V**2 / (1 - V**2) * log(hi / lo) / (2 * h)
        out[i] = contrast - (1 - fraction) * clocks[i] / 2
    if fraction != 0.5:
        q = [6 * out[i] / ((1 - fraction) * (2 * fraction - 1)) for i in "13"]
        out["lap"] = float(r.TWO @ ([clocks[i] for i in r.STATIONS] + q))
    return out


def replay(linear, case):
    free, carried = {}, {}
    h = 1e-5
    for i in SHOTS + CHECK:
        lo, hi = (flight(case, linear, i, a) for a in (-h, h))
        echo, signal, tag, watch = np.log(hi / lo) / (2 * h)
        free[i] = V**2 / (1 - V) * (signal - echo)
        carried[i] = watch - tag + V / (1 - V) * (echo - tag)
    out = {}
    clocks = r.read_clocks(case["echo"])
    for key, values in (("free", free), ("watch", carried)):
        decoded = read(clocks, {i: values[i] for i in SHOTS})
        decoded["held_error"] = values[CHECK] - decoded["held"]
        out[key] = decoded
    out["geometric_residual"] = case["physical_scalar"] - 4 * out["free"]["lap"]
    out["quarter"] = split(linear, case, clocks)
    out["midpoint"] = split(linear, case, clocks, 0.5)
    return out


def targets():
    # Dimensionless eta r² Lambda, conditional on a specified entropy and response.
    results = {}
    for key, line in codata_area.sources().items():
        results[key] = [
            15 / (8 * pi) * line[name + "_nats"]
            for name in ("lower_99", "estimated", "upper_99")
        ]
    a, b = results["F"], results["R"]
    return dict(
        counts_sha256=sha256(codata_area.COUNTS.read_bytes()).hexdigest(),
        nominal=15 * log(19 / 11) / (8 * pi * 6144),
        from_simulated_counts=results,
        ratio_R_over_F=[b[0] / a[2], b[2] / a[0]],
    )


def gains():
    rows = []
    for i in range(9):
        v = np.eye(9)[i]
        data = read(
            dict(zip(r.STATIONS, v[:6], strict=True)),
            dict(zip(SHOTS, v[6:], strict=True)),
        )
        rows.append([data["lap"], data["held"]])
    weights = abs(np.array(rows))
    return dict(
        tips=weights[:6].sum(axis=0).tolist(), means=weights[6:].sum(axis=0).tolist()
    )


def report():
    tree = json.loads((OUT.parent.parent / "row_27/tree_reply.json").read_text())
    assert tree["manifest"] == json.loads(r.OUT.read_text())["manifest"]
    synthetic = {
        name: replay(np.array(tip.CALIBRATIONS[name][0]), case)
        for name, case in r.cases().items()
    }
    zero = np.zeros(3)
    dust = r.control(zero, r.G / 2, 4 * np.eye(3), dict.fromkeys(r.sr.ALL, zero))
    synthetic["zero_pressure_trace"] = replay(zero, dust)
    return dict(
        manifest=tree["manifest"],
        markers=dict(zip(tree["labels"], tree["names"], strict=True)),
        echo_control={
            i: [tree["trials"]["2" + i]["return_gap"], sqrt(r.square("2" + i))]
            for i in SHOTS + CHECK
        },
        first_hops={i: tree["trials"]["2" + i]["hops"] for i in "13"},
        conditional_targets=targets(),
        gains_lap_and_held=gains(),
        synthetic=synthetic,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
