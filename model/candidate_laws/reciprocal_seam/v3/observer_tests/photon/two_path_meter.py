"""Test the two-path speed estimator on a clocked apparatus with known flight times."""
import json
from math import asin, log, pi, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.read_beacon_evidence import unwrap_clicks
from model.candidate_laws.reciprocal_seam.v3.clocks.audit import GAP, SWING, UNIT, pulse_probabilities


def corrected_difference(hand, arrival_indices, turnaround):
    near, far = (hand[i] for i in arrival_indices)
    return (far - near) - (turnaround[1] - turnaround[0])


def control():
    # Synthetic locally inertial apparatus. Each pair is launched simultaneously
    # from a single clock. Distances and turnaround delays are specified separately.
    distances = np.array([1.0, 2.0])
    reference_delays = np.array([0.5, 0.5])
    candidate_delays = np.array([0.75, 1.75])
    scenarios = [("equal speeds", 1.0), ("half speed", 0.5)]
    times = np.arange(41) / 4
    copies = 4_194_304
    rng = np.random.default_rng(20261202)
    clicks = rng.binomial(copies, pulse_probabilities(times, GAP))
    phases = np.array(unwrap_clicks(clicks, copies))
    hand = (phases - phases[0]) / (UNIT * GAP)

    # A simultaneous bound for every measured angle. A phase difference uses
    # two endpoints. The control samples often enough to follow each winding.
    epsilon = sqrt(log(2 * clicks.size / 0.01) / (2 * copies))
    angle_error = asin(sqrt(2) * epsilon / SWING)
    if not np.all((np.diff(phases) > 2 * angle_error) & (np.diff(phases) < pi - 2 * angle_error)):
        raise ValueError("Clock winding is unresolved")
    diff_error = 2 * angle_error / (UNIT * GAP)
    sample_at = {t: i for i, t in enumerate(times)}
    reference_indices = [sample_at[t] for t in 2 * distances + reference_delays]
    reference = corrected_difference(hand, reference_indices, reference_delays)
    results = []
    for name, speed in scenarios:
        candidate_indices = [sample_at[t] for t in 2 * distances / speed + candidate_delays]
        candidate = corrected_difference(hand, candidate_indices, candidate_delays)
        if min(reference, candidate) <= diff_error:
            raise ValueError("Range difference is unresolved")
        lower = (reference - diff_error) / (candidate + diff_error)
        upper = (reference + diff_error) / (candidate - diff_error)
        if not lower <= speed <= upper:
            raise ValueError("Control failed to recover its independently set speed")
        results.append({
            "control": name, "supplied_speed_ratio": speed,
            "corrected_speed_ratio_from_hand_clicks": round(reference / candidate, 6),
            "simultaneous_99_percent_bounds": [round(lower, 6), round(upper, 6)],
            "ratio_if_turnaround_difference_is_ignored": round(reference / np.diff(hand[candidate_indices])[0], 6),
        })
    if results[1]["simultaneous_99_percent_bounds"][1] >= results[0]["simultaneous_99_percent_bounds"][0]:
        raise ValueError("Control cannot distinguish equal and slower propagation")
    return {
        "scope": "Supplied null reference, fixed paths, and known turnaround delays in a synthetic apparatus.",
        "range_units": distances.tolist(),
        "reference_turnaround_in_pulses": reference_delays.tolist(),
        "candidate_turnaround_in_pulses": candidate_delays.tolist(),
        "independent_preparations_per_quadrature": copies, "controls": results,
    }


if __name__ == "__main__":
    print(json.dumps(control(), indent=2))
