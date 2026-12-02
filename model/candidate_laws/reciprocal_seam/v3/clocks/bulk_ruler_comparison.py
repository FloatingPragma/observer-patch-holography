"""Compare two pulse calibrations on released clock counts and the central beacon."""
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.cosmology import PIXEL_AREA
from model.candidate_laws.reciprocal_seam.openwave.row_28.read_beacon_evidence import read
from .audit import GAP, pulse_probabilities


def compare():
    folder = Path(__file__).resolve().parent
    counts = json.loads((folder / "stock-spectroscopy.json").read_text())
    beacon = read()
    first_turn, first_emission, first_reception = beacon["matched_crests"][0]
    last_turn, last_emission, last_reception = beacon["matched_crests"][-1]
    local_pulses = [last_emission - first_emission, last_reception - first_reception]
    # The added beacon instrument applies one pulse per productive appointment.
    # A phase fit returns frequency per exposure; it supplies no SI frequency.
    family_log = log(2 * counts["tested_quadratures"] / (1 - counts["conditional_simultaneous_coverage"]))
    planck_time_seconds = 5.391247e-44
    models = []
    max_difference = 0.0
    for label, pulse_duration in (("one Planck time", 1.0), ("cell crossing convention", sqrt(float(PIXEL_AREA)))):
        outside = 0
        observed_quadratures = 0
        for group in counts["groups"]:
            bins = np.asarray(group["bins_exposure_preparations_cosine_sine"])
            pulses, trials, cosine, sine = bins.T
            observed = np.column_stack((cosine, sine)) / trials[:, None]
            halfwidth = np.sqrt(family_log / (2 * trials))
            # Evaluate the same physical hand in Planck-time units for each
            # assignment. The detector responds to accumulated phase.
            predictions = pulse_probabilities(pulses * pulse_duration, GAP / pulse_duration)
            native = pulse_probabilities(pulses, GAP)
            max_difference = max(max_difference, float(np.abs(predictions - native).max()))
            outside += int((np.abs(observed - predictions) > halfwidth[:, None]).sum())
            observed_quadratures += observed.size
        if observed_quadratures != counts["tested_quadratures"]:
            raise ValueError("Incomplete clock census")
        models.append({
            "pulse_assignment": label,
            "duration_in_planck_times": pulse_duration,
            "native_clock_quadratures": observed_quadratures,
            "quadratures_outside_joint_99_percent_bounds": outside,
            "beacon_source_and_receiver_elapsed_seconds_under_assignment": [
                n * pulse_duration * planck_time_seconds for n in local_pulses
            ],
        })
    if max_difference > 1e-12:
        raise ValueError("Unit conversion changed the detector prediction")
    return {
        "clock_models": models,
        "max_absolute_probability_change_from_native_clock": max_difference,
        "first_and_last_identified_beacon_turns": [first_turn, last_turn],
        "beacon_source_and_receiver_pulses": local_pulses,
        "clock_ratio_99_percent": beacon["simultaneous_99_percent"],
        "independent_bulk_proper_shell_area": beacon["independently_measured_proper_shell_area"],
    }


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
