"""From two signed field channels to the missing component of mean position."""

import json
from math import exp, sqrt

import numpy as np

from . import beacon_motion as motion
from . import beacon_panel
from . import beacon_reading as b
from .registration import HERE, digest

RAW = HERE / "beacon_moments.json"


def locate(row, n):
    # No earlier stops or dynamics.
    a, c, h = map(int, row)
    assert (h - a - c) % 3 == 0
    w = (h - a - c) // 3
    counts = np.array([n - h, w + a, w + c, w])
    assert counts.min() >= 0 and counts.sum() == n
    return counts / n


def chart(pk, kv):
    # Hypothesis to test on PV,PW,KW,VW. Equal arms and equal sides.
    alpha = kv / 3
    beta = pk - alpha
    if not min(alpha, beta) > 0:
        raise ValueError("No positive height or no angular separation")
    return np.array(
        [
            [sqrt(alpha), 0, 0],
            [-sqrt(alpha) / 2, sqrt(3 * alpha) / 2, 0],
            [0, 0, sqrt(beta)],
        ]
    )


def coordinates(counters, basis):
    return np.array(counters) @ basis


def decode(data, pk, kv):
    p, k, v = np.array(data["calibration"])
    assert abs(np.linalg.det([k - p, v - p])) > 1
    assert np.array_equal(3 * p - k - v, data["fourth"])
    assert data["home"] == [0, 0, 0] and data["balanced"] == [0, 0, 3]
    unit = chart(pk, kv)
    sites = coordinates([[0, 0, 0], [1, 0, 1], [0, 1, 1], [-1, -1, 1]], unit)
    n = motion.N
    probs = {key: locate(row, n) for key, row in data["totals"].items()}
    positions = {
        key: coordinates(np.array(row) / n, unit) for key, row in data["totals"].items()
    }
    assert set(positions) == {str(k) for k in range(16)}
    p = np.array([probs[str(j)] for j in range(16)])
    x = np.array([positions[str(j)] for j in range(16)])
    assert abs(p @ sites - x).max() < 1e-13
    return sites, p, x


def make():
    data = json.loads(RAW.read_bytes())
    plan = json.loads(b.PLAN.read_bytes())
    ref = json.loads(motion.CHECKS.read_bytes())
    assert data["panel_sha256"] == digest(beacon_panel.FILE)
    assert data["forecast_sha256"] == digest(b.PLAN)
    assert data["manifest_sha256"] == plan["manifest_sha256"] == ref["manifest_sha256"]
    assert data["trials"] == motion.N and data["scale"] == 972
    records = {}
    for label, raw in data["readings"].items():
        cal = plan["forecasts"][label]
        arms = cal["entries"]
        pk, kv = arms["PK"]["square"], arms["KV"]["square"]
        beta = pk - kv / 3
        assert beta - 4 * b.SQUARE / 3 > 0.034
        sites, p, x = decode(raw, pk, kv)
        all_d = np.array(cal["squares"])
        err = abs(((sites[:, None, :] - sites) ** 2).sum(axis=2) - all_d).max()
        assert err < 2 * b.SQUARE
        check = abs(p - np.array(ref["locations"]) / motion.N).max()
        assert check < 2 * motion.ERR
        _, tau = motion.frame(cal)
        vel = motion.velocity(x, tau)
        records[label] = {
            "height": sqrt(beta),
            "height_bounds": [
                sqrt(beta - 4 * b.SQUARE / 3),
                sqrt(beta + 4 * b.SQUARE / 3),
            ],
            "sites": sites.tolist(),
            "maximum_held_out_square_difference": err,
            "maximum_direct_frequency_difference": check,
            "site_fractions": p.tolist(),
            "positions": x.tolist(),
            "velocities": vel.tolist(),
        }
    h, r = (records[l] for l in "HR")
    q, shift = motion.align(np.array(r["sites"]), np.array(h["sites"]))
    return {
        "manifest_sha256": data["manifest_sha256"],
        "readings_sha256": digest(RAW),
        "forecast_sha256": digest(b.PLAN),
        "direct_sha256": digest(motion.CHECKS),
        "reports": records,
        "maximum_position_difference": motion.largest(
            np.array(r["positions"]) @ q + shift - h["positions"]
        ),
        "maximum_velocity_difference": motion.largest(
            np.array(r["velocities"]) @ q - h["velocities"]
        ),
        "additional_sampling_risk": 2
        * 128
        * exp(-2 * motion.N * (motion.ERR - 1e-10) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
