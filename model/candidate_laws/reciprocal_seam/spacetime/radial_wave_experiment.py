"""Blind radial-source inference from two endpoint click trains of a finite wave control."""

import argparse
import json
from math import acos, log, pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
CELLS = 24  # Number of intervals, with 23 interior sites.
PERIOD = 2 * CELLS
SHOTS = 2**26
CAL_BRIGHTNESS = 0.75
SEED = 2026120224


def propagate(profile):
    """Evolve the local Dirichlet stencil from rest; sample one interior site per endpoint."""
    current = profile.copy()
    previous = np.zeros_like(current)
    previous[1:-1] = (current[:-2] + current[2:]) / 2  # time -1 equals time +1
    signal = np.empty((2, PERIOD))
    for t in range(PERIOD):
        signal[:, t] = current[[1, -2]]
        following = np.zeros_like(current)
        following[1:-1] = current[:-2] + current[2:] - previous[1:-1]
        previous, current = current, following
    if not np.allclose(current, profile, atol=1e-12, rtol=0):
        raise ValueError("Initial displacement did not return after one control period")
    return signal


def clicks(signal, rng):
    probability = (1 + signal) / 2
    if not np.all((0 <= probability) & (probability <= 1)):
        raise ValueError("Field amplitude exceeds registered detector range")
    return rng.binomial(SHOTS, probability)


def harmonic(counts, mode):
    reference = np.cos(mode * pi * np.arange(PERIOD) / CELLS)
    return 2 * np.mean((2 * np.asarray(counts) / SHOTS - 1) * reference)


def acquire():
    preparation, detector = (np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(2))
    cal_records = []
    for mode in (1, 2, 3):
        profile = CAL_BRIGHTNESS * np.sin(mode * pi * np.arange(CELLS + 1) / CELLS)
        profile[[0, -1]] = 0
        cal_records.append(clicks(propagate(profile), detector).tolist())

    points = preparation.choice(np.arange(3, CELLS - 2), size=8, replace=False)
    source_lists = [[(int(site), float(preparation.uniform(0.45, 0.85)))] for site in points]
    source_lists += [[(4, 0.33), (19, 0.44)], [(6, 0.46), (17, 0.27)]]
    recordings, codebook = {}, {}
    for case_number, source_number in enumerate(preparation.permutation(len(source_lists)), 1):
        label = f"S{case_number:02d}"
        sources = source_lists[source_number]
        codebook[label] = sources
        profile = np.zeros(CELLS + 1)
        for site, brightness in sources:
            profile[site] += brightness
        left, right = propagate(profile)
        recordings[label] = {
            "left_training": clicks(left, detector).tolist(),
            "left_held": clicks(left, detector).tolist(),
            "right_held": clicks(right, detector).tolist(),
        }
    return cal_records, recordings, codebook


def corrected_amplitude(value, gain, width):
    gains = (gain - width / CAL_BRIGHTNESS, gain + width / CAL_BRIGHTNESS)
    if gains[0] <= 0:
        raise ValueError("Endpoint calibration does not resolve a positive gain")
    corners = [v / g for v in (value - width, value + width) for g in gains]
    return value / gain, (min(corners), max(corners))


def infer(first, second):
    a, (alo, ahi) = first
    b, (blo, bhi) = second
    if alo <= 0:
        raise ValueError("First source mode unresolved")
    ratios = [v / u for v in (blo, bhi) for u in (alo, ahi)]
    lo, hi = max(-2, min(ratios)), min(2, max(ratios))
    if lo > hi or abs(b / a) > 2:
        raise ValueError("Radius outside the declared interval")
    sqlo = 0 if blo <= 0 <= bhi else min(blo**2, bhi**2)
    sqhi = max(blo**2, bhi**2)
    return {
        "r": acos(b / (2 * a)) / pi,
        "r_band": (acos(hi / 2) / pi, acos(lo / 2) / pi),
        "third": b**2 / a - a,
        "third_band": (sqlo / ahi - ahi, sqhi / alo - alo),
    }


def overlap(x, y):
    return bool(max(x[0], y[0]) <= min(x[1], y[1]))


def rounded(values):
    return np.round(values, 9).tolist()


def analyze(calibration, records):
    # Six calibration coefficients and six observed coefficients per case.
    # This bound holds jointly even for harmonics estimated on the same clicks.
    width = sqrt(4 * log(2 * (6 + 6 * len(records)) / 0.01) / (PERIOD * SHOTS))
    gains = np.zeros((2, 3))
    for row_number, counts_by_endpoint in enumerate(calibration):
        mode = row_number + 1
        gains[0, row_number] = harmonic(counts_by_endpoint[0], mode) / CAL_BRIGHTNESS
        # The same standing mode appears reflected in the right endpoint's inward frame.
        gains[1, row_number] = (-1)**(mode + 1) * harmonic(counts_by_endpoint[1], mode) / CAL_BRIGHTNESS
    predictions = {}
    for label, data in records.items():
        left = [corrected_amplitude(harmonic(data["left_training"], m), gains[0, m-1], width)
                for m in (1, 2)]
        estimate = infer(*left)
        held_left = corrected_amplitude(harmonic(data["left_held"], 3), gains[0, 2], width)
        right = [corrected_amplitude(harmonic(data["right_held"], m), gains[1, m-1], width)
                 for m in (1, 2, 3)]
        right_estimate = infer(*right[:2])
        right_forecast = [left[0][1], (-left[1][1][1], -left[1][1][0]), estimate["third_band"]]
        predictions[label] = {
            "left_r_fraction": rounded(estimate["r"]), "left_range_band": rounded(estimate["r_band"]),
            "right_r_fraction": rounded(right_estimate["r"]), "right_range_band": rounded(right_estimate["r_band"]),
            "left_first_two_corrected": rounded([x[0] for x in left]),
            "predicted_third_and_band": rounded([estimate["third"], *estimate["third_band"]]),
            "held_left_third_and_band": rounded([held_left[0], *held_left[1]]),
            "held_right_corrected_three": rounded([v[0] for v in right]),
            "held_left_third_pass": overlap(held_left[1], estimate["third_band"]),
            "right_modes_passing_left_prediction": [overlap(x, y[1]) for x, y in zip(right_forecast, right)],
        }
    return predictions, rounded(gains), rounded(width)


def measure():
    calibration, recordings, truth = acquire()
    predictions, gains, width = analyze(calibration, recordings)
    errors, reflection_errors = [], []
    for label, sources in truth.items():
        result = predictions[label]
        if len(sources) == 1:
            actual = sources[0][0] / CELLS
            errors.append(abs(result["left_r_fraction"] - actual))
            reflection_errors.append(abs(result["left_r_fraction"] + result["right_r_fraction"] - 1))
            lower, upper = result["left_range_band"]
            right_lower, right_upper = result["right_range_band"]
            if not (lower <= actual <= upper and right_lower <= 1 - actual <= right_upper
                    and result["held_left_third_pass"] and all(result["right_modes_passing_left_prediction"])):
                raise ValueError(f"Single-source blind readout failed for {label}")
        elif result["held_left_third_pass"] or result["right_modes_passing_left_prediction"] != [True, True, False]:
            raise ValueError(f"Unresolved two-source control did not separate for {label}")
    return {
        "schema": "oph.radial-finite-wave-blind-experiment.v1",
        "construction": "Dirichlet interval with 24 equal intervals, one constant angular channel, unit wave Courant number. From a localized displacement at rest the stencil advances u(t+1,j)=u(t,j-1)+u(t,j+1)-u(t-1,j). Each inward detector samples its adjacent interior site's displacement over 48 ticks. Each click has probability (1+displacement)/2. All 23 interior modes propagate. Three signed frequency projections use an independently synchronized launch reference. Pure standing-wave preparations calibrate both detectors before the blinded acquisitions.",
        "blinding": "The decoder gets anonymous left and right click streams and calibration only. It fits the first two modes from the left training stream before evaluating an independently sampled left third mode and the right first three modes. Locations, brightnesses and source multiplicities are accessed only for the final scoring.",
        "simultaneous_confidence": "99% conditional on independent Bernoulli copies within each acquisition, the calibrated linear detector and the declared local dynamics. Weighted Hoeffding bounds on six calibration coefficients and six observed coefficients per anonymous preparation are combined by union bound. Coefficient ratio bounds include calibration uncertainty.",
        "scope": "This finite wave control has specified endpoints and localized initial displacements. It tests the radial signature and its change of origin on this instrument. Native Reciprocal Seam field amplitudes, a calibrated native sky direction and the identification of a physical radial interval require separate evidence.",
        "seed": SEED, "lattice_intervals": CELLS, "time_samples": PERIOD,
        "shots_per_time": SHOTS, "standing_wave_calibration_amplitude": CAL_BRIGHTNESS,
        "measured_mode_gains_left_right": gains, "uniform_harmonic_halfwidth": width,
        "single_source_count": len(errors), "mixtures_rejected_at_both_endpoints": len(truth) - len(errors),
        "maximum_left_error_fraction_of_interval": rounded(max(errors)),
        "maximum_two_endpoint_complement_error_fraction": rounded(max(reflection_errors)),
        "predictions": predictions,
        "unblinded_source_sites_and_brightness": {k: [[s, rounded(b)] for s, b in v] for k, v in truth.items()},
        "recorded_click_counts": {"calibration_by_mode_and_endpoint": calibration, "blind_cases": recordings},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure()
    if args.verify:
        if result != json.loads((HERE / "radial_wave_experiment.json").read_text()):
            raise ValueError("Radial wave experiment differs from the registered result")
    else:
        print(json.dumps(result, indent=2))
