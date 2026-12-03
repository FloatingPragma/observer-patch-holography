"""Reconstruct relative motion from clocked, independently sampled target receipts."""

import argparse
import json
from math import cos, log, sin, sqrt
from pathlib import Path

import numpy as np

from .stationary_tag import SHOTS, acquire
from .stationary_tag_repeat import change, fit

OUT = Path(__file__).with_name("relative-motion.json")
EPOCHS = (0, 1, 2, 3, 4)
SEED = 202612030924
EPS = sqrt(2 * log(2 * 7 * len(EPOCHS) * 19 / 0.01) / SHOTS)


def z_turn(theta):
    c, s = cos(theta), sin(theta)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def speed_bound(vector, error):
    norm = np.linalg.norm(vector)
    return [max(0, norm - error), norm + error]


def read_arm(target, origin, turn_rate, rng):
    frames = []
    for t in EPOCHS:
        # The surveyed frame is set by the clock drive before the target is read.
        reference = z_turn(-turn_rate * t)
        position = reference @ (target(t) - origin(t))
        radius = np.linalg.norm(position)
        counts = acquire(radius, position / radius, 0.64 - 0.024 * t, np.eye(3), rng)
        result = fit(counts, EPS)
        assert (
            np.linalg.norm(np.array(result["position"]) - position)
            < result["position_radius"]
        )
        frames.append(
            {
                "observer_clock": t,
                "origin_survey": origin(t).tolist(),
                "axes_survey": reference.tolist(),
                "target_tag": "prepared-source-A",
                "counts": counts,
                "fit": result,
            }
        )
    fitted = [f["fit"] for f in frames]
    p = np.array([r["position"] for r in fitted])
    errors = np.array([r["position_radius"] for r in fitted])
    dt = EPOCHS[-1] - EPOCHS[0]
    velocity = (p[-1] - p[0]) / dt
    bound = (errors[0] + errors[-1]) / dt
    return {
        "frames": frames,
        "net_position_change": (p[-1] - p[0]).tolist(),
        "mean_displacement_velocity": velocity.tolist(),
        "velocity_ball_radius": bound,
        "speed_of_mean_displacement_interval": speed_bound(velocity, bound),
        "range_and_bearing_change": change(fitted[0], fitted[-1]),
    }


def score_straight(arm):
    fitted = [f["fit"] for f in arm["frames"]]
    x, y = [np.array(r["position"]) for r in fitted[:2]]
    checks = []
    for t, sample in zip(EPOCHS[2:], fitted[2:], strict=True):
        forecast = (1 - t) * x + t * y
        error = (t - 1) * fitted[0]["position_radius"] + t * fitted[1][
            "position_radius"
        ]
        miss = np.linalg.norm(np.array(sample["position"]) - forecast)
        assert miss < error + sample["position_radius"]
        checks.append(
            {
                "clock": t,
                "position_predicted_from_0_and_1": forecast.tolist(),
                "distance_to_held_fit": miss,
                "combined_error_radius": error + sample["position_radius"],
            }
        )
    return checks


def run():
    rng = np.random.default_rng(SEED)
    x0 = np.array([3.25, 0.0, 0.0])
    line_velocity = np.array([0.55, 0.0, 0.0])
    circle_rate = 0.24

    def parked(t):
        return x0

    def fixed(t):
        return np.zeros(3)

    def line(t):
        return x0 + t * line_velocity

    def follow_line(t):
        return t * line_velocity

    def circle(t):
        return z_turn(circle_rate * t) @ x0

    arms = {}
    for name, target, origin, rate in (
        ("parked_fixed_axes", parked, fixed, 0.0),
        ("radial_fixed_axes", line, fixed, 0.0),
        ("radial_comoving_origin", line, follow_line, 0.0),
        ("circular_fixed_axes", circle, fixed, 0.0),
        ("circular_tracking_axes", circle, fixed, circle_rate),
        ("circular_wrong_rotation", circle, fixed, circle_rate / 2),
        ("parked_rotating_axes", parked, fixed, circle_rate),
    ):
        arms[name] = read_arm(target, origin, rate, rng)
    for name in ("parked_fixed_axes", "radial_fixed_axes", "radial_comoving_origin"):
        arms[name]["held_linear_predictions"] = score_straight(arms[name])
    for name in (
        "parked_fixed_axes",
        "radial_comoving_origin",
        "circular_tracking_axes",
    ):
        a = arms[name]
        assert a["speed_of_mean_displacement_interval"][0] == 0
        assert a["speed_of_mean_displacement_interval"][1] < 0.09
    for name in (
        "circular_fixed_axes",
        "circular_wrong_rotation",
        "parked_rotating_axes",
    ):
        assert arms[name]["range_and_bearing_change"]["bearing_change_deg"][0] > 20
    assert arms["radial_fixed_axes"]["speed_of_mean_displacement_interval"][0] > 0.49
    return {
        "scope": "Commissioned position instrument. Timed source trajectories, axis rotations and frame baselines are prepared or surveyed inputs. The readout reconstructs relative displacement velocities from detector counts. It does not calibrate native spacetime or measure instantaneous velocity.",
        "seed": SEED,
        "simulated_replicas_per_binary_setting": SHOTS,
        "joint_99_signed_mean_radius": EPS,
        "clock_exposures": EPOCHS,
        "arms": arms,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    d = json.loads(json.dumps(run(), allow_nan=False))
    if args.verify:
        assert d == json.loads(OUT.read_bytes())
        print("Verified 35 acquisitions and nine held-out position predictions.")
    else:
        print(json.dumps(d, indent=2))
