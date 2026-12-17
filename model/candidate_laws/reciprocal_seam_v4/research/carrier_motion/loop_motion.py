"""Align the two pulse receivers using four shared sightings. Compare
all predicted spot frequencies, displacements and oriented currents."""

import json
from math import atan2, exp, log, pi, sqrt

import numpy as np

from . import loop_reading as reader
from .loop_reading import NAMES, PANELS, PLAN
from .registration import HERE, digest

HELD = HERE / "loop_controls.json"
CLOCK = HERE / "loop_clock.json"


def calibration(data):
    raw = json.loads(CLOCK.read_bytes())
    assert (
        raw["registered"] == data["addresses"]
        and raw["manifest_sha256"] == data["manifest_sha256"]
    )
    n = raw["trials"]
    assert n == 2**28
    eps = 0.0003
    out = {}
    for count, peer in enumerate("DHI", 4):
        row = raw["at_G"][peer]
        assert row["write_at_G"] == count
        assert (
            max(abs(np.array(row["G_peer_neither"]) / n - np.array([1, 1, 7]) / 9))
            < eps
        )
        contrast = {}
        for w, hits in row["equal_opposite_zero"].items():
            equal, opposite, zero = np.array(hits) / n
            contrast[w] = float((zero - equal).mean())
            assert max(abs(zero - equal - 2 * (2 * float(w) - 1) / 45)) < 2 * eps
        equal, opposite, zero = np.array(row["equal_opposite_zero"]["0.5"]) / n
        assert (
            max(abs(equal - 4 / 27)) < eps
            and max(abs(opposite - 5 / 54)) < eps
            and max(abs(zero - 4 / 27)) < eps
        )
        e = float(equal.mean())
        o = float(2 * opposite.mean() - e)
        lo, hi = log((e - eps) / (o + 3 * eps)), log((e + eps) / (o - 3 * eps))
        p = np.array(row["left_after_visit"]) / n
        assert max(abs(p - [0.5, 0.5, 0, 1])) < eps
        c, s = p[0] - p[1], p[3] - p[2]
        angles = [
            atan2(s + a, c + b)
            for a in (-2 * eps, 2 * eps)
            for b in (-2 * eps, 2 * eps)
        ]
        lower, upper = min(angles) / hi, max(angles) / lo
        assert lower < pi / (2 * log(4)) < upper
        out[peer] = {
            "mean_filter_differences": contrast,
            "interval": atan2(s, c) / log(e / o),
            "bounds": [lower, upper],
        }
    return out


def align(left, right):
    a, b = [m[[NAMES.index(i) for i in "GHIK"]] for m in (left, right)]
    rot = np.linalg.solve(a[1:] - a[0], b[1:] - b[0])
    shift = b[0] - a[0] @ rot
    assert abs(rot.T @ rot - np.eye(3)).max() < 1e-12
    assert abs(left @ rot + shift - right).max() < 1e-12
    return rot, shift


def compare(a, b):
    delta = a - b
    return {
        "mean_position": float(np.linalg.norm(delta, axis=-1).max()),
        "mean_velocity_per_write": float(
            np.linalg.norm(np.diff(delta, axis=1), axis=-1).max()
        ),
    }


def run():
    data = reader.read()
    forecasts = json.loads(PLAN.read_bytes())
    control = json.loads(HELD.read_bytes())
    assert control["forecast_sha256"] == digest(PLAN)
    assert forecasts["angles_sha256"] == digest(reader.ports.FILE)
    assert forecasts["pulse_sha256"] == control["pulse_sha256"] == digest(reader.INPUT)
    assert (
        data["manifest_sha256"]
        == control["manifest_sha256"]
        == forecasts["manifest_sha256"]
    )
    assert control["registered"] == data["addresses"]
    assert control["counts_per_stop"] == 2**26
    results, cert = reader.estimate(data)
    times = calibration(data)
    maps = {key: reader.chart(data, key) for key in PANELS}
    observed = np.array([t["arrivals"] for t in control["trials"]]) / 2**26
    assert observed.shape == (6, 31, 9) and np.all(observed.sum(axis=-1) == 1)
    track = observed @ maps["H"][:9]
    aligned = {}
    reports = {}
    for key, values in results.items():
        chart = maps[key]
        r, s = align(chart, maps["H"])
        pinned = {
            i: np.asarray(y) / forecasts["scale"]
            for i, y in forecasts["predictions"][key].items()
        }
        for label, x in [
            ("sites", values),
            ("net_current", reader.current(values)),
            ("opposite", reader.controls(values)),
            ("positions", chart),
        ]:
            assert np.max(abs(pinned[label] - x)) < 0.0000051
        other = np.array([t["opposite"][key] for t in control["trials"]]) / 2**26
        observations = {
            "location": np.max(abs(pinned["sites"] - observed)),
            "current": np.max(abs(pinned["net_current"] - reader.current(observed))),
            "opposite": np.max(abs(pinned["opposite"] - other)),
        }
        assert (
            observations["location"] < 0.001455 and observations["current"] < 0.002905
        )
        assert observations["opposite"] < 0.001455
        x = chart[2] + values @ (chart[:9] - chart[2])
        aligned[key] = x @ r + s
        steps = np.diff(x[0], axis=0)
        three = steps[3:6]
        clocks = np.array([times[p]["interval"] for p in "DHI"])
        reports[key] = {
            "maximum_held_errors": {k: float(v) for k, v in observations.items()},
            "position_minimum_estimate": float(values.min()),
            "position_maximum_estimate": float(values.max()),
            "rotation_into_H": r.tolist(),
            "translation_into_H": s.tolist(),
            "mean_positions_from_G": x[0].tolist(),
            "three_displacements_at_G": three.tolist(),
            "per_active_modular_interval": (three / clocks[:, None]).tolist(),
            "velocity_singular_values": np.linalg.svd(three, compute_uv=False).tolist(),
            "against_held": compare(aligned[key], track),
        }
    joint = data["paired_sum_control"]
    a = np.array(joint["H"])
    assert np.array_equal(a, -np.array(joint["K"]))
    unmatched = abs(a + np.array(joint["independent_K"])) / joint["units"]
    risk = 2 * 3348 * exp(-2 * 2**30 * ((0.0008 - 1e-7) * 0.954 / 5) ** 2)
    risk += 2 * 2046 * exp(-2 * 2**26 * (0.00065 - 1e-10) ** 2)
    return {
        "manifest_sha256": data["manifest_sha256"],
        "forecast_sha256": digest(PLAN),
        "held_sha256": digest(HELD),
        "settings": len(data["terminal_early"]),
        "conditional_risk_bound": risk,
        "clock_sha256": digest(CLOCK),
        "clock_sampling_bound": 2 * 345 * exp(-2 * 2**28 * (0.0003 - 1e-10) ** 2),
        "at_G": times,
        "conditional_coefficients": cert,
        "current_cases_per_team": int(reader.current(observed).size),
        "mismatched_pairs_over_one_eighth": int((unmatched > 1 / 8).sum()),
        "G_I_source_frequency_difference_at_ten": float(
            (observed[0, 10] - observed[1, 10])[[6, 8]].sum()
        ),
        "phase_control_separation_at_one": float(
            np.linalg.norm(track[3, 1] - track[4, 1])
        ),
        "between_receivers": compare(aligned["K"], aligned["H"]),
        "panels": reports,
        "third_velocity_error_bound": 2
        * sqrt(3)
        * 0.0008
        * float(np.linalg.norm(maps["H"][:9] - maps["H"][2], axis=1).sum()),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
