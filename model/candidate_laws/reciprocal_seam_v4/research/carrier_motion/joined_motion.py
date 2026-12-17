"""Compare two distance surveys and follow the mean of a release at A.

Each reconstruction uses only its own four reference readings. The other
five, the pulse forecasts and the second frame are checks.
"""

import json
from math import exp, sqrt

import numpy as np

from . import joined_range as r
from .loop_motion import CLOCK, HELD, calibration
from .registration import HERE, digest

DATA = HERE / "joined_motion.json"
PIN = "7254577f8af22063e1731668b2b4b5ee3273b453d23349918c86f37ae3273fea"
TIMED = np.array([3, 4, 5, 8, 9, 10, 13, 14, 15])


def index(labels):
    return [r.NAMES.index(ch) for ch in labels]


def points(d, anchors, m):
    """Take the first station as origin. Difference removes unknown spread."""
    i, *rest = index(anchors)
    gram = (d[rest, i, None] + d[i, rest] - d[np.ix_(rest, rest)]) / 2
    u = np.linalg.cholesky(gram)
    products = (m[:, i, None] + d[i, rest] - m[:, rest]) / 2
    return np.linalg.solve(u, products.T).T


def reconstruct(d, anchors, m):
    x = points(d, anchors, d)
    assert np.max(abs(((x[:, None] - x) ** 2).sum(axis=2) - d)) < 1e-12
    mu = points(d, anchors, m)
    ids = index(anchors)
    predictions = m[:, ids[0], None] + d[ids[0]] - 2 * mu @ x.T
    # Coefficients of the same prediction as an affine function of
    # the four input means. A fifth, independent mean has its own error.
    bary = np.linalg.solve(x[ids[1:]].T, x.T).T
    weights = np.column_stack((1 - bary.sum(axis=1), bary))
    offset = d[ids[0]] - weights @ d[ids[0], ids]
    assert abs(m[:, ids] @ weights.T + offset - predictions).max() < 1e-12
    limits = (1 + abs(weights).sum(axis=1)) * r.MOVING
    errors = abs(predictions - m).max(axis=0)
    assert np.all(errors < limits)
    least = float(np.linalg.svd(x[ids[1:]], compute_uv=False)[-1])
    bound = sqrt(3) * r.MOVING / least
    assert bound < 0.0214
    return (
        x,
        mu,
        {
            "max_held_error": float(max(errors)),
            "per_station_limits": limits.tolist(),
            "mean_position_error": bound,
        },
    )


def pooled(series):
    def decode(k, h):
        n = 2 ** (33 + 2 * k)
        assert 0 <= k <= 8 and len(h) == 17 and all(0 <= i <= n for i in h)
        return 18.25 + 35.75 * 2**k * (2 * np.array(h) / n - 1)

    return np.stack([decode(*series[i]) for i in r.NAMES], axis=1)


def align(x, y):
    # The second survey must be able to locate B, A, C and F after
    # the transformation determined by only G, D, H and I.
    i, *rest = index("GDHI")
    u = np.linalg.solve(x[rest] - x[i], y[rest] - y[i])
    v = y[i] - x[i] @ u
    assert abs(u @ u.T - np.eye(3)).max() < 1e-12
    assert abs(x @ u + v - y).max() < 1e-12
    return u, v


def check_21(measured, m):
    # Independent of the globally repeated three directions. See
    # the three equality cases in the proof in Appendix N.
    local = {e for e in r.ALL if m[e] <= 2}
    needed = local | {"AE", "CH", "FI"}
    known = {e: r.identify(measured[e], m[e]) for e in needed}
    assert len(local) == 18 and all(
        known[e] == ((1, 0) if m[e] == 1 else (2, 2)) for e in local
    )
    assert (known["AE"], known["CH"], known["FI"]) == ((8, 8), (5, 4), (1, 0))
    # C is the origin. The three rows a,b,-g have mutual products -q.
    a, b, minus_g = np.eye(3, dtype=int)
    g = -minus_g
    return r.ranges([b - a, b, 0 * a, a, a - b, b + g, a + g, 2 * a + g, a + g + b])


def fixed(result, held):
    measured = {**result["measured"], **{e: r.readout(h) for e, h in held.items()}}
    m = result["step_counts"]
    pred = check_21(measured, m)
    assert pred == {e: tuple(v) for e, v in result["squared"].items()}
    assert all(r.identify(measured[e], m[e]) == pred[e] for e in r.ALL)
    delta = {e: abs(v - r.norm(pred[e])) for e, v in measured.items()}
    return {
        "held_squared": {e: measured[e] for e in held},
        "largest_held_error": max(delta[e] for e in held),
        "largest_error": max(delta.values()),
    }


def check_controls(controls):
    k, a, b = controls["CI"]
    odd = (a - b) / 2 ** (27 + k)
    changed = r.readout(controls["FI_reverse_DG"])
    assert abs(odd) > 0.17 and changed > 3.20
    return {"normalized_quarter_turn_difference": odd, "FI_reversing_DG": changed}


def population(side, d, m):
    """Retrospective test of height. Use the two separate triples as
    well as the four anchors already used to locate the mean."""
    origin, j, k = index("BAG" if side == r.SIDES[0] else "DEF")
    den = 2 * (1 - 2 * r.Q)
    triple = (
        2 * d[origin, j] + d[origin, k] + 3 * m[:, origin] - 2 * m[:, j] - m[:, k]
    ) / den
    i, *rest = index("BACF" if side == r.SIDES[0] else "GDHI")
    four = (3 + 3 * m[:, i] - m[:, rest].sum(axis=1)) / den
    if side == r.SIDES[1]:
        four = 1 - four
    return four, triple


def compare_sightings(raw, estimates):
    earlier = json.loads(HELD.read_bytes())
    assert earlier["manifest_sha256"] == raw["manifest_sha256"]
    assert earlier["forecast_sha256"] == digest(r.PULSE)
    assert earlier["names"] == r.NAMES and earlier["preparations"][2] == "A"
    assert all(earlier["registered"][i] == n for i, n in raw["holders"].items())
    n = earlier["counts_per_stop"]
    counts = np.array(earlier["trials"][2]["arrivals"])[r.STOPS]
    assert n == 2**26 and np.all(counts.sum(axis=1) == n)
    fraction = counts[:, index("ACEFG")].sum(axis=1) / n
    limit = 6 * r.MOVING / (2 * (1 - 2 * r.Q)) + 0.00065
    results = {}
    for label, x in zip(["four", "three"], estimates, strict=True):
        err = float(abs(x - fraction).max())
        assert err < limit < 0.115
        results[label] = {"ACEFG": x.tolist(), "max_difference": err}
    return results


def run():
    raw = json.loads(DATA.read_bytes())
    plan = json.loads(r.PLAN.read_bytes())
    fixed_data = json.loads(r.DATA.read_bytes())
    clock = json.loads(CLOCK.read_bytes())
    assert raw["forecast_sha256"] == digest(r.PLAN) == PIN
    replay = json.loads(json.dumps(r.freeze()))
    # The pinned file is exact. A last-bit change in BLAS can change
    # rounding to eight decimal places when recomputing the pulse means.
    for side in r.SIDES:
        expected = plan["surveys"][side]["mean_squared"]
        survey = replay["surveys"][side]
        assert abs(np.asarray(survey["mean_squared"]) - expected).max() < 1.01e-8
        survey["mean_squared"] = expected
    assert plan == replay
    for key in (
        "run",
        "release",
        "seed",
        "manifest_sha256",
        "holders",
        "registration_sha256",
    ):
        assert raw[key] == fixed_data[key]
    assert raw["manifest_sha256"] == clock["manifest_sha256"]
    assert all(clock["registered"][k] == v for k, v in raw["holders"].items())
    assert raw["stops"] == r.STOPS and raw["start"] == "A"
    times = calibration(
        {"addresses": clock["registered"], "manifest_sha256": clock["manifest_sha256"]}
    )
    dt = np.tile([times[k]["interval"] for k in "DHI"], 3)
    assert all(
        1.111 < times[k]["bounds"][0] < times[k]["bounds"][1] < 1.156 for k in "DHI"
    )
    surveys = {}
    aligned = []
    for side in r.SIDES:
        prop = plan["surveys"][side]
        anchors = plan["anchors"][side]
        assert list(raw["held"][side]) == plan["unused"]
        fixed_report = fixed(prop, raw["held"][side])
        d = r.squared(prop["squared"])
        m = pooled(raw["pools"][side])
        x, mu, checks = reconstruct(d, anchors, m)
        displacement = np.diff(mu, axis=0)[TIMED]
        velocity = displacement / dt[:, None]
        dt_error = np.tile(
            [
                max(abs(t - times[k]["interval"]) for t in times[k]["bounds"])
                for k in "DHI"
            ],
            3,
        )
        vel_error = (
            2 * checks["mean_position_error"]
            + np.linalg.norm(velocity, axis=1) * dt_error
        ) / 1.111
        errors = abs(m - prop["mean_squared"]).max(axis=0)
        limits = r.MOVING + 0.000805 * d.sum(axis=1) + 1e-8
        assert np.all(errors < limits)
        if not aligned:
            target = x
        u, v = align(x, target)
        aligned.append((x @ u + v, mu @ u + v, velocity @ u))
        surveys[side] = {
            "anchors": anchors,
            "height_comparison": compare_sightings(raw, population(side, d, m)),
            "fixed": fixed_report,
            "controls": check_controls(raw["controls"][side]),
            **checks,
            "pulse_forecast_error": float(max(errors)),
            "pulse_limits": limits.tolist(),
            "positions": x.tolist(),
            "mark_means": mu.tolist(),
            "mean_velocities": velocity.tolist(),
            "velocity_error_limits": vel_error.tolist(),
            "into_first": {
                "rotation_or_reflection": u.tolist(),
                "translation": v.tolist(),
            },
        }
    assert (
        surveys[r.SIDES[0]]["controls"]["normalized_quarter_turn_difference"]
        < 0
        < surveys[r.SIDES[1]]["controls"]["normalized_quarter_turn_difference"]
    )
    differences = {
        k: float(np.linalg.norm(a - b, axis=1).max())
        for k, a, b in zip(["stations", "means", "velocities"], *aligned, strict=True)
    }
    assert differences["means"] < 0.0428 and differences["velocities"] < 0.0856 / 1.111
    # Signed means on 72 pairs (idle and mixed), eight control
    # questions and two sets of nine senders at seventeen stops.
    risk = 304 * exp(-((0.00061 - 1e-8) ** 2) * 2**27) + 612 * exp(
        -((0.00011 - 1e-8) ** 2) * 2**32
    )
    assert risk < 8e-20 and 0.00011 * 35.75 < r.MOVING
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "joined_forecast_sha256": PIN,
        "motion_sha256": digest(DATA),
        "clock_sha256": digest(CLOCK),
        "earlier_sightings_sha256": digest(HELD),
        "stationary_and_motion_sampling_bound": risk,
        "plane_separation": sqrt((1 - 2 * r.Q) / 3),
        "timed_start_stops": TIMED.tolist(),
        "active_intervals_at_G": dt.tolist(),
        "surveys": surveys,
        "maximum_differences": differences,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
