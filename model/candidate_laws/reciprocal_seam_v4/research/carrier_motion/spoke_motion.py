"""Infer the four mark probabilities from the three outer means alone."""

import json
from math import sqrt

import numpy as np

from . import spoke_range as arm
from .registration import HERE, digest

DATA = HERE / "spoke_motion.json"
CLOCK = HERE / "loop_clock.json"


def infer(d, outer):
    # Eliminate the weight at G by normalization before reading G.
    # Rows of a are the responses at D,H,I to changing the three weights.
    a = d[1:, 1:] - d[1:, :1]
    least = float(np.linalg.svd(a, compute_uv=False)[-1])
    assert least > 2.78
    partial = np.linalg.solve(a, (outer - d[1:, 0]).T).T
    return np.column_stack((1 - partial.sum(axis=1), partial)), least


def align(source, target):
    # Four correspondences, allowing an improper orthogonal change.
    x, y = source - source[0], target - target[0]
    u, _, vt = np.linalg.svd(x.T @ y)
    r = u @ vt
    shift = target[0] - source[0] @ r
    return r, shift


def controls():
    counts = json.loads(arm.RAW.read_bytes())["tip_reversed_and_half_turn"]
    out = {}
    for pair, series in counts.items():
        a, b, c, d = arm.means(series)
        assert abs(c - d) < 2 * arm.EPSILON
        if pair == "DH":
            assert b - a > 0.11
        else:
            assert abs(a - b) < 2 * arm.EPSILON
        out[pair] = [b - a, d - c]
    return out


def previous_comparisons(d, manifest):
    """Compare the two local predictions only after fitting the ranges."""
    files = {
        "stationary": HERE / "boundary_ruler.json",
        "angles": HERE / "split_compare.json",
    }
    a, b = (json.loads(p.read_bytes()) for p in files.values())
    assert manifest == a["manifest_sha256"] == b["manifest_sha256"]
    assert b["field_sha256"] == digest(files["stationary"])
    idx = ["ABCDEFGHI".index(k) for k in arm.STATIONS]
    raw = a["surveys"]["ABCDEFGHI"]
    x = np.array(raw["profiles"])[idx]
    assert np.array_equal(3 * x[0], x[1:].sum(axis=0))
    stationary = np.array(raw["squared_ranges"])[np.ix_(idx, idx)]
    outer = np.triu_indices(4, 1)
    assert sorted(stationary[outer]) == [1, 1, 1, 3, 3, 3]
    errors = {}
    for team, record in b["teams"].items():
        pos = np.asarray(record["positions"])[idx]
        dist = ((pos[None, :] - pos[:, None]) ** 2).sum(axis=-1)
        errors[team] = float(abs(d - dist).max())
    lo = np.triu_indices(3, 1)
    gap = float(np.min(abs(stationary[1:, 1:] - d[1:, 1:])[lo]))
    assert max(errors.values()) < 0.00007 and gap > 0.105
    return {
        "sha256": {k: digest(f) for k, f in files.items()},
        "max_angular_discrepancies": errors,
        "min_stationary_tip_gap": gap,
    }


def run():
    readings = json.loads(DATA.read_bytes())
    frozen = json.loads(arm.PREDICTION.read_bytes())
    clock = json.loads(CLOCK.read_bytes())
    assert readings["forecast_sha256"] == digest(arm.PREDICTION)
    assert frozen == arm.freeze()
    assert readings["attempts_per_question"] == arm.SHOTS
    assert readings["stops"] == frozen["stops"] and readings["senders"] == arm.STATIONS
    assert (
        clock["manifest_sha256"]
        == readings["manifest_sha256"]
        == frozen["manifest_sha256"]
    )
    assert all(clock["registered"][k] == v for k, v in readings["stations"].items())
    from .loop_motion import calibration

    times = calibration(
        {"addresses": clock["registered"], "manifest_sha256": clock["manifest_sha256"]}
    )
    dt = np.array([times[k]["interval"] for k in "DHI"])
    pulse = json.loads(arm.PULSES.read_bytes())
    idx = [pulse["names"].index(k) for k in arm.STATIONS]
    panels = {}
    aligned = {}
    target = None
    for label, order in zip(arm.PANELS, ["GDHI", "IHDG"], strict=True):
        prop = frozen["predictions"][label]
        d = np.array(prop["squared"])
        observed = 2.25 - 30 * arm.means(readings["copies"][label])
        assert observed.shape == (4, 4)
        p, least = infer(d, observed[:, 1:])
        centre = p @ d[:, 0]
        check = float(abs(centre - observed[:, 0]).max())
        err = float(abs(observed - np.asarray(prop["unlabelled_means"])).max())
        # Conditional bounds given the common shape and four-site support.
        error = sqrt(3) * (arm.RANGE_ERROR + arm.MOVING_ERROR) / least
        assert error < 0.00114
        predicted_error = (
            arm.MOVING_ERROR + arm.RANGE_ERROR + np.linalg.norm(d[1:, 0]) * error
        )
        assert check < predicted_error < 0.0038
        # Compare to the previous independent pulse predictions. The
        # five omitted probabilities have true value zero on these cuts.
        prior = (
            np.array(pulse["predictions"][prop["pulse_listener"]]["sites"][0][3:7])[
                :, idx
            ]
            / pulse["scale"]
        )
        budget = (
            arm.RANGE_ERROR + arm.MOVING_ERROR + 0.000805 * max(d.sum(axis=1)) + 5.1e-8
        )
        assert err < budget < 0.0083
        coefficient = np.diff(p[:, 1:], axis=0)
        motion = float(np.linalg.svd(coefficient, compute_uv=False)[-1])
        assert motion > 0.124 and 2 * sqrt(3) * error < 0.004
        x = arm.frame(d, order)
        if target is None:
            target = x
        r, s = align(x, target)
        positions = p @ x
        velocities = np.diff(positions, axis=0) / dt[:, None]
        aligned[label] = [x @ r + s, positions @ r + s, velocities @ r]
        panels[label] = {
            "inversion_smallest_singular": least,
            "outer_probability_error_bound": error,
            "centre_error_bound": predicted_error,
            "centre_max_error": check,
            "pulse_forecast_error_bound": budget,
            "pulse_forecast_max_error": err,
            "previous_probability_max_difference": float(abs(prior - p).max()),
            "minimum_motion_singular": motion,
            "probabilities": p.tolist(),
            "locations": x.tolist(),
            "positions": positions.tolist(),
            "velocities": velocities.tolist(),
            "comparisons": previous_comparisons(d, readings["manifest_sha256"]),
            "rotate_into_forward": r.tolist(),
            "shift_into_forward": s.tolist(),
        }
    return {
        "manifest_sha256": readings["manifest_sha256"],
        "signal_sha256": digest(arm.RAW),
        "forecast_sha256": digest(arm.PREDICTION),
        "moving_sha256": digest(DATA),
        "clock_sha256": digest(CLOCK),
        "clock": dt.tolist(),
        "reversed_tip": controls(),
        "reconstructions": panels,
        "largest_disagreements": {
            k: float(np.linalg.norm(x - y, axis=1).max())
            for k, x, y in zip(
                ["stations", "positions", "velocities"], *aligned.values(), strict=True
            )
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
