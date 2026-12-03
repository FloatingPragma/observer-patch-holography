"""Compare clocked radar positions, witnessed tag clocks and a second observer."""

import argparse
import json
from math import sqrt
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_name("radar-rest-test.json")
SPEED = 1.25
BOOST = 0.30
QUANTUM = 1 / 4096
JITTER = 1 / 4096
EPS = QUANTUM / 2 + JITTER
TIMES = (0.0, 1.0, 2.0, 3.0, 4.0)


def tick(value, rng):
    return round((value + rng.uniform(-JITTER, JITTER)) / QUANTUM) * QUANTUM


def scale_band(interval, error=EPS):
    return [interval - error, interval + error]


def delta(a, b):
    return [b[0] - a[1], b[1] - a[0]]


def quotient(a, b):
    assert b[0] > 0
    corners = [p / q for p in a for q in b]
    return [min(corners), max(corners)]


def overlaps(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def calibration(rng):
    records = []
    for nominal in (2.0, 5.0, 7.0):
        # The target's stationary clock independently logs its reply latency.
        departure = 10.0
        dwell = 0.21 + 0.11 * nominal
        records.append(
            {
                "surveyed_distance": nominal,
                "observer_launch": tick(departure, rng),
                "observer_return": tick(departure + 2 * nominal / SPEED + dwell, rng),
                "target_turnaround": tick(dwell, rng),
            }
        )
    durations = [
        scale_band(
            r["observer_return"] - r["observer_launch"] - r["target_turnaround"],
            3 * EPS,
        )
        for r in records
    ]
    # Distances 2 and 5 train the speed. Distance 7 is never used in its fit.
    speed = quotient([6.0, 6.0], delta(*durations[:2]))
    forecast = quotient([14.0, 14.0], speed)
    assert overlaps(forecast, durations[2])
    return {
        "lamp_echoes": records,
        "signal_speed_interval_from_near_and_middle": speed,
        "held_far_corrected_duration_measured": durations[2],
        "held_far_corrected_duration_predicted": forecast,
    }


def acquire(beta, boost, clock_law, rng):
    records = []
    for t in TIMES:
        x = 3.5 + SPEED * beta * t
        if clock_law == "lorentz":
            g = 1 / sqrt(1 - boost**2)
            t_observer = g * (t - boost * x / SPEED)
            x_observer = g * (x - boost * SPEED * t)
            tag_clock = t * sqrt(1 - beta**2)
        elif clock_law == "shared_clock":
            t_observer = t
            x_observer = x - boost * SPEED * t
            tag_clock = t
        else:
            raise ValueError("Unknown comparison clock")
        assert x_observer > 0
        # The prompt-return benchmark sends a nonce both ways. Each pair of
        # observer readings identifies the same reflection and tag clock event.
        records.append(
            {
                "tag": "calibrated-transponder",
                "echo_sequence": len(records),
                "launch_tick": tick(t_observer - x_observer / SPEED, rng),
                "receive_tick": tick(t_observer + x_observer / SPEED, rng),
                "clock_copied_from_tag_at_reflection": tick(tag_clock, rng),
            }
        )
    return records


def unpack(records, rulers):
    speed = rulers["signal_speed_interval_from_near_and_middle"]
    times = [scale_band((r["launch_tick"] + r["receive_tick"]) / 2) for r in records]
    light_times = [
        scale_band((r["receive_tick"] - r["launch_tick"]) / 2) for r in records
    ]
    range_bands = [[d[0] * speed[0], d[1] * speed[1]] for d in light_times]
    # Velocity is expressed as a fraction of the local signal speed. The
    # surveyed ruler's absolute scale cancels in this ratio.
    beta = quotient(delta(*light_times[:2]), delta(*times[:2]))
    held_beta = quotient(delta(*light_times[2:][::2]), delta(*times[2:][::2]))
    assert overlaps(beta, held_beta)
    tag_dilation = quotient(
        delta(
            *(
                scale_band(records[i]["clock_copied_from_tag_at_reflection"])
                for i in (2, 4)
            )
        ),
        delta(times[2], times[4]),
    )
    return {
        "radar_event_times": times,
        "radar_ranges": range_bands,
        "beta_fitted_from_first_two_echoes": beta,
        "held_beta_from_echoes_two_and_four": held_beta,
        "held_tag_clock_ticks_per_observer_tick": tag_dilation,
    }


def gamma_inverse(beta):
    a, b = beta
    lower_abs = 0 if a <= 0 <= b else min(abs(a), abs(b))
    high_abs = max(abs(a), abs(b))
    return [sqrt(1 - high_abs**2), sqrt(1 - lower_abs**2)]


def study():
    rng = np.random.default_rng(202612031045)
    anchors = [calibration(rng), calibration(rng)]
    panels = {}
    for label, beta, clock_law in (
        ("parked_target", 0.0, "lorentz"),
        ("forward_target", 0.55, "lorentz"),
        ("target_comoving_with_b", BOOST, "lorentz"),
        ("reverse_target", -0.35, "lorentz"),
        ("shared_clock_control", 0.55, "shared_clock"),
    ):
        observations = [acquire(beta, shift, clock_law, rng) for shift in (0.0, BOOST)]
        a, b = [unpack(o, c) for o, c in zip(observations, anchors, strict=True)]
        initial = a["beta_fitted_from_first_two_echoes"]
        expected = {
            "lorentz": [(v - BOOST) / (1 - v * BOOST) for v in initial],
            "shared_clock": [v - BOOST for v in initial],
        }
        results = {}
        for name in expected:
            time_prediction = (
                gamma_inverse(expected[name]) if name == "lorentz" else [1.0, 1.0]
            )
            time_a = gamma_inverse(initial) if name == "lorentz" else [1.0, 1.0]
            results[name] = {
                "predicted_b_relative_speed": expected[name],
                "predicted_a_tag_clock_rate": time_a,
                "predicted_b_tag_clock_rate": time_prediction,
                "matches_all_held_measurements": all(
                    (
                        overlaps(
                            expected[name], b["held_beta_from_echoes_two_and_four"]
                        ),
                        overlaps(time_a, a["held_tag_clock_ticks_per_observer_tick"]),
                        overlaps(
                            time_prediction, b["held_tag_clock_ticks_per_observer_tick"]
                        ),
                    )
                ),
            }
        assert results[clock_law]["matches_all_held_measurements"]
        assert sum(s["matches_all_held_measurements"] for s in results.values()) == 1
        if label == "parked_target":
            assert initial[0] <= 0 <= initial[1]
            intervals = a["radar_ranges"]
            assert max(r[0] for r in intervals) <= min(r[1] for r in intervals)
        if label == "target_comoving_with_b":
            relative = b["held_beta_from_echoes_two_and_four"]
            assert relative[0] <= 0 <= relative[1]
            intervals = b["radar_ranges"]
            assert max(r[0] for r in intervals) <= min(r[1] for r in intervals)
        panels[label] = {
            "records_by_observer": observations,
            "a": a,
            "b": b,
            "predictions": results,
        }
    return {
        "scope": "Commissioned collinear prompt-echo comparison, with surveyed fiducials and two prescribed forward clock/kinematics models. Signal speed, radar coordinate and tag clock references are separate detector records. No native particle or physical units assumed.",
        "timestamp_error_radius": EPS,
        "independently_supplied_relative_observer_speed_in_signal_units": BOOST,
        "stationary_calibration_by_observer": anchors,
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(study(), allow_nan=False))
    if args.verify:
        assert result == json.loads(OUT.read_bytes())
        print("Verified both held ruler echoes and five clock/frame comparisons.")
    else:
        print(json.dumps(result, indent=2))
