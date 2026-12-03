"""Transfer one measured terminal-hand calibration to a different v3 carrier."""
import argparse
import json
from math import pi
from pathlib import Path

import numpy as np

from .audit import SWING, UNIT, digest, likelihood_fit, matching_frequency, pulse_probabilities


HERE = Path(__file__).resolve().parent
INPUT = HERE / "stock-spectroscopy.json"
PREDICTED_RATE_RATIOS = (1.0, 0.999, 1.001)
PLANCK_TIME_S = 5.391247e-44
PLANCK_TIME_STANDARD_UNCERTAINTY_S = 0.000060e-44


def bin_values(group):
    exposure, n, cosine, sine = np.asarray(group["bins_exposure_preparations_cosine_sine"]).T
    hits = np.column_stack((cosine, sine))
    if n.sum() != group["acquired_sources"] or np.any(n <= 0) or np.any((hits < 0) | (hits > n[:, None])):
        raise ValueError("Invalid stock-spectroscopy counts")
    return exposure, n, hits


def frequency_set(groups, family_log):
    """Invert the joint clock-count bounds over one complete frequency alias."""
    allowed = [(0., 12.)]
    for group in groups:
        exposures, sizes, hits = bin_values(group)
        for exposure, n, quadratures in zip(exposures, sizes, hits, strict=True):
            bound = np.sqrt(family_log / (2 * n))
            for axis, clicks in enumerate(quadratures):
                allowed = matching_frequency(allowed, int(exposure), axis, clicks / n, bound)
    return allowed


def score_prediction(groups, rate, uncertainty, family_log, factor):
    """Bound count error plus phase uncertainty inherited from the reference."""
    failures = 0
    largest = 0.
    for group in groups:
        exposures, n, hits = bin_values(group)
        reference_error = SWING * UNIT * exposures * factor * uncertainty
        counting_error = np.sqrt(family_log / (2 * n))
        predicted = pulse_probabilities(exposures, factor * rate)
        discrepancy = np.abs(hits / n[:, None] - predicted)
        normalized = discrepancy / (counting_error + reference_error)[:, None]
        failures += int(np.count_nonzero(normalized > 1))
        largest = max(largest, float(normalized.max()))
    return {"target_to_reference_rate": factor, "quadratures_outside_predictive_bound": failures,
            "largest_fraction_of_predictive_bound": largest}


def analyze(path):
    archive = json.loads(path.read_text())
    reference, = [g for g in archive["groups"] if (g["carrier"], g["stock"], g["arm"])
                  == ("level10", "held_reference", "outbound")]
    targets = [g for g in archive["groups"] if g["carrier"] == "level202_r3000"]
    if {(g["stock"], g["arm"]) for g in targets} != {
            (stock, arm) for stock in ("held_reference", "formed_weak_pair")
            for arm in ("outbound", "corrected_return")} or len(targets) != 4:
        raise ValueError("Expected both Level 202 stocks and arms")
    trials = 2 * sum(len(g["bins_exposure_preparations_cosine_sine"]) for g in [reference, *targets])
    family_log = np.log(2 * trials / 0.01)
    exposure, n, hits = bin_values(reference)
    rate = likelihood_fit(exposure, n, hits)
    reference_intervals = frequency_set([reference], family_log)
    if len(reference_intervals) != 1:
        raise ValueError("The reference has unresolved within-branch aliases")
    lo, hi = reference_intervals[0]
    if not lo <= rate <= hi:
        raise ValueError("Reference likelihood estimate lies outside its count enclosure")
    error = max(rate - lo, hi - rate)
    predictions = [score_prediction(targets, rate, error, family_log, ratio)
                   for ratio in PREDICTED_RATE_RATIOS]
    # The forecasts above use the reference alone. Below, invert the four held-out
    # count tables to bound a common target rate independently of the reference.
    target_intervals = frequency_set(targets, family_log)
    ratio_intervals = [[a / hi, b / lo] for a, b in target_intervals]
    cycles_per_pulse = rate * UNIT / (2 * pi)
    period_scale = UNIT / (2 * pi * PLANCK_TIME_S)
    return {
        "release": archive["release"], "input_sha256": digest(path),
        "reference": {"carrier": reference["carrier"], "stock": reference["stock"], "arm": reference["arm"],
                      "acquisitions": int(n.sum()), "estimated_radians_per_exposure_unit": rate,
                      "allowed_rate_intervals_0_to_12": reference_intervals,
                      "cycles_per_booked_pi_over_6_pulse": cycles_per_pulse,
                      "cycles_per_booked_pulse_count_enclosure": [lo * UNIT / (2 * pi), hi * UNIT / (2 * pi)]},
        "target": {"carrier": targets[0]["carrier"], "stocks": sorted({g["stock"] for g in targets}),
                   "arms": sorted({g["arm"] for g in targets}),
                   "acquisitions_per_arm": sum(g["acquired_sources"] for g in targets if g["arm"] == "outbound"),
                   "tested_quadratures": trials - 2 * len(exposure), "predictions": predictions,
                   "common_target_rate_intervals_0_to_12": target_intervals,
                   "common_target_to_reference_frequency_ratio_intervals": ratio_intervals},
        "conditional_simultaneous_coverage": 0.99, "reference_and_target_quadratures": trials,
        "absolute_calibration": {
            "independent_physical_frequency_on_these_records": None,
            "seconds_per_booked_pulse_given_identified_hand_frequency_Hz":
                "cycles_per_booked_pi_over_6_pulse / identified_hand_frequency_Hz",
            "seconds_per_booked_pulse_enclosure_given_joint_positive_frequency_and_count_bounds":
                "[lower_cycles_per_pulse / upper_hand_frequency_Hz, upper_cycles_per_pulse / lower_hand_frequency_Hz]",
            "one_planck_time_per_booked_pulse_hypothesis": {
                "pulse_seconds": PLANCK_TIME_S, "pulse_seconds_standard_uncertainty": PLANCK_TIME_STANDARD_UNCERTAINTY_S,
                "hand_frequency_hz": rate * period_scale,
                "hand_frequency_hz_count_enclosure_at_nominal_planck_time": [lo * period_scale, hi * period_scale]
            },
            "alias_condition": "Frequencies separated by 12 radians per native exposure unit give identical booked-pulse readings. Absolute frequency conversion uses the registered two-mode branch.",
            "clock_scope": "The clock readings were booked at the material source. The receipts do not timestamp each receiver repair or each freely propagating signal."
        }
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "frequency-transfer.json")
    args = parser.parse_args()
    receipt = analyze(INPUT)
    args.output.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    print(json.dumps(receipt["target"], indent=2))


if __name__ == "__main__":
    main()
