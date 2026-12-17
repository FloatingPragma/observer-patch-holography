"""Infer positions and predict untouched releases without using the source settings.

The phase matrix comes from the calibration signs. Each listener gets
four station readings on independent copies and one idle sign per cut.
"""

import json
from itertools import combinations_with_replacement
from math import atan2, log, pi, sqrt

import numpy as np

from . import focus_source as src
from . import joined_motion as joint
from . import joined_range as r
from .loop_motion import CLOCK, calibration
from .registration import HERE, digest

RAW = HERE / "focus_signs.json"
PLAN = HERE / "focus_forecast.json"
STOPS = list(range(1, 18))
PAIRS = list(combinations_with_replacement(range(16), 2))
EPS = 6e-7
SCALE = 10**8
SIGNED_TRIALS = 2**48
OBS = "CD"
GROUPS = ["ACEFG", "BDHI"]


def active_intervals(a, home, meetings):
    records = {}
    error = 0.0003
    assert a["clock_trials"] == 2**28
    for t, name in meetings:
        v = a[f"at_{home}"][name]
        assert v[f"write_at_{home}"] == t
        assert (
            max(
                abs(
                    np.array(v[f"{home}_peer_neither"]) / 2**28
                    - np.array([1, 1, 7]) / 9
                )
            )
            < error
        )
        for w, counts in v["equal_opposite_zero"].items():
            e, m, z = np.array(counts) / 2**28
            assert max(abs(z - e - 2 * (2 * float(w) - 1) / 45)) < 2 * error
        e, m, z = np.array(v["equal_opposite_zero"]["0.5"]) / 2**28
        assert np.max(abs(np.stack([e - 4 / 27, m - 5 / 54, z - 4 / 27]))) < error
        even = e.mean()
        odd = 2 * m.mean() - even
        p = np.array(v["left_after_visit"]) / 2**28
        assert max(abs(p - [0.5, 0.5, 0, 1])) < error
        c, s = p[0] - p[1], p[3] - p[2]
        tau = atan2(s, c) / log(even / odd)
        lo = atan2(s - 2 * error, c + 2 * error) / log(
            (even + error) / (odd - 3 * error)
        )
        hi = atan2(s + 2 * error, c - 2 * error) / log(
            (even - error) / (odd + 3 * error)
        )
        records[home + name] = {
            "interval": float(tau),
            "bounds": [float(lo), float(hi)],
        }
    return records


def clock():
    a = json.loads(src.PILOT.read_bytes())
    b = json.loads(CLOCK.read_bytes())
    assert b["manifest_sha256"] == a["manifest_sha256"]
    assert all(b["registered"][k] == n for k, n in a["holders"].items())
    g = calibration(
        {"addresses": b["registered"], "manifest_sha256": b["manifest_sha256"]}
    )
    records = active_intervals(a, "D", enumerate("CEG", 2))
    for peer in "DHI":
        records["G" + peer] = {k: g[peer][k] for k in ["interval", "bounds"]}
    assert all(
        1.11 < v["bounds"][0] < pi / (2 * log(4)) < v["bounds"][1] < 1.16
        for v in records.values()
    )
    # DG is a common record. Count it once in either calibration.
    dt = [
        sum(records[k]["interval"] for k in ("DC", "DE", bridge, "GH", "GI"))
        for bridge in ("DG", "GD")
    ]
    assert abs(dt[0] - dt[1]) < 0.01
    return records, dt


def free():
    """Prediction using the fixed gates, with no mask after launch at cut 1."""
    active = json.loads((HERE / "end_map.json").read_bytes())["layers"]
    gate = np.eye(9, dtype=complex)
    steps = []
    for t in STOPS:
        steps.append(gate.copy())
        for edge in active[t % len(active)]:
            i, j = joint.index(edge)
            gate[[i, j]] = (1 - 1j) * gate[[i, j]] / 2 + (1 + 1j) * gate[[j, i]] / 2
    return np.asarray(steps)[:, :, src.ROWS]


def weights(d, anchors):
    # Maps (1,m_1,...,m_4) into the five signed contributions.
    table = np.column_stack((np.ones(5), d[np.ix_(src.ROWS, joint.index(anchors))]))
    inv = np.linalg.inv(table)
    assert np.linalg.norm(table @ inv - np.eye(5)) < 1e-11
    return inv


def signed(count, n=SIGNED_TRIALS):
    assert 0 <= count <= n
    return 2 * count / n - 1


def reads(rows, anchors):
    values = []
    for trial in rows:
        assert len(trial) == 2
        for v in trial:
            assert set(v) == set("*" + anchors)
            values.append([signed(v[l]) for l in "*" + anchors])
    y = np.array(values)
    assert y.shape == (16, 5)
    gain = y[:, 0]
    assert gain.min() > 0.0285
    out = 8 * (1 - y[:, 1:] / gain[:, None])
    # Use the observed ratio for a bound even when contrast is anomalous.
    error = 8 * EPS * (1 + abs(1 - out / 8).max(axis=1)) / (gain - EPS)
    assert error.max() < 0.00034
    return gain, out, error


def predict(t, d, anchors, rows, dt):
    idx = joint.index(anchors)
    inv = weights(d, anchors)
    gain, m, eps = reads(rows, anchors)
    w = np.column_stack((np.ones(16), m)) @ inv
    x = joint.points(d, anchors, d)
    partial = np.zeros((16, 9))
    partial[:, idx] = m
    pos = joint.points(d, anchors, partial)
    rho = m[:, 0] - (pos * pos).sum(axis=1)
    least = np.linalg.svd(x[idx[1:]], compute_uv=False)[-1]
    pe = sqrt(3) * eps / least
    re = eps + pe * (2 * np.linalg.norm(pos, axis=1) + pe)
    assert pe.max() < 0.00182 and re.max() < 0.012
    # On the nominal instrument every cut but the first of the last
    # preparation should give a point. This class is read from the counts.
    point = abs(rho) <= re
    assert np.array_equal(np.where(~point)[0], [14])
    all_m = w @ d[src.ROWS]
    assert (
        np.max(abs(np.sum((pos[:, None] - x) ** 2, axis=-1) + rho[:, None] - all_m))
        < 1e-11
    )
    station_gain = np.sum(abs(inv[1:] @ d[src.ROWS]), axis=0)
    assert station_gain.max() < 5.00001
    pair = w @ d[np.ix_(src.ROWS, src.ROWS)] @ w.T
    geometry = np.sum((pos[:, None] - pos) ** 2, axis=-1)
    assert np.max(abs(pair - geometry - rho[:, None] - rho)) < 1e-10
    # Predict the distribution on a fresh copy from the two sets of
    # signs. The matrix is fitted only to the calibration pilot.
    linear = np.zeros((10, 8))
    linear[:5, :4] = inv[1:].T
    linear[5:9, 4:] = inv[1:, 1:].T
    sensitivity = np.linalg.norm(np.linalg.solve(t, linear), 2)
    assert sensitivity < 122
    walk = free()
    prob = []
    limits = []
    for k, (u, v) in enumerate(w.reshape(8, 2, 5)):
        y = np.linalg.solve(t, np.r_[u, v[1:], 0])
        a = y[:5] + 1j * y[5:]
        norm = np.linalg.norm(a)
        prob.append(abs(walk @ (a / norm)) ** 2)
        # The distance of two normalized rays is at most the error
        # on the unnormalized vector divided by its estimated norm.
        err = np.linalg.norm(eps[2 * k : 2 * k + 2]) * 2 * sensitivity / norm
        limits.append(float(err))
    assert max(limits) < 0.018
    velocity = (pos[1::2] - pos[::2]) / dt
    # Relative error on the five comparisons. Their certified sum
    # lies inside [5.55,5.80] even before specializing the bounds.
    ve = (
        pe[::2]
        + pe[1::2]
        + max(dt - 5.55, 5.80 - dt) * np.linalg.norm(velocity, axis=1)
    ) / 5.55
    return {
        "anchors": anchors,
        "idle": gain.tolist(),
        "input_error": eps.tolist(),
        "stations": x.tolist(),
        "positions": pos.tolist(),
        "point_error": pe.tolist(),
        "excess": rho.tolist(),
        "excess_bound": re.tolist(),
        "point": point.tolist(),
        "velocities": velocity.tolist(),
        "velocity_bound": ve.tolist(),
        "station_means": all_m.tolist(),
        "station_gains": station_gain.tolist(),
        "pairs": [float(pair[i, j]) for i, j in PAIRS],
        "projective_gain": float(sensitivity),
        "sighting_bounds": limits,
        "predicted_sightings": np.rint(SCALE * np.asarray(prob))
        .astype(np.int64)
        .tolist(),
    }


def freeze():
    data = json.loads(RAW.read_bytes())
    pilot = json.loads(src.PILOT.read_bytes())
    for key in (
        "run",
        "release",
        "seed",
        "manifest_sha256",
        "holders",
        "registration_sha256",
    ):
        assert data[key] == pilot[key]
    assert data["cuts"] == [1, 6] and data["attempts"] == SIGNED_TRIALS
    t, _ = src.measure()
    d = src.matrix()
    timing, dt = clock()
    listeners = {
        name: predict(t, d, src.ANCHORS[name], data["panels"][name], dt[k])
        for k, name in enumerate(OBS)
    }
    return {
        "manifest_sha256": data["manifest_sha256"],
        "signs_sha256": digest(RAW),
        "pilot_sha256": digest(src.PILOT),
        "program_sha256": data["program_sha256"],
        "prior_clock_sha256": digest(CLOCK),
        "ruler_sha256": digest(r.PLAN),
        "schedule_sha256": digest(HERE / "end_map.json"),
        "order": r.NAMES,
        "stops": STOPS,
        "scale": SCALE,
        "clock": timing,
        "intervals": dt,
        "pair_indices": PAIRS,
        "listeners": listeners,
    }


if __name__ == "__main__":
    print(json.dumps(freeze(), indent=1))
