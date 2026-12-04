"""Compare the central journal with the native aperture and calibrated cosmology branches."""

import argparse
import csv
import json
from math import expm1, log, sqrt, tanh
from pathlib import Path

from model.cosmology import GYR, postdictions

from .central import digest, require

HERE = Path(__file__).resolve().parent
LAST = 7904
FUTURE = 2 * LAST
PLANCK_TIME_SECONDS = 5.391247e-44


def aperture(version):
    """Cardinality of a whole dual-triangular (honeycomb) hop disk."""
    return 1 + 3 * version * (version + 1) // 2


def radius_rate(first_count, last_count, versions):
    return log(last_count / first_count) / (2 * versions)


def compare():
    data = HERE / "central-series.tsv"
    central = json.loads((HERE / "central.json").read_text())
    with data.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    counts = [int(row["cumulative_origins"]) for row in rows]
    arrivals = [int(row["new_origins"]) for row in rows]
    require(len(rows) == LAST + 1 and all(int(row["version"]) == k for k, row in enumerate(rows)),
            "Unexpected central series")
    total = 0
    for k, (known, arrived) in enumerate(zip(counts, arrivals, strict=True)):
        total += arrived
        require(known == total <= aperture(k), f"Unexpected count at version {k}")
    for run in central["runs"]:
        require(aperture(run["core_radius_native_hops"]) == run["reporting_owners"],
                "Ideal aperture count differs from the run's geometric selection")

    cuts = (0, 1, 2, 16, 64, 256, 1024, 1976, 2582, 3000, 3952, 7904)
    count_readings = [{"version": k, "origins": counts[k], "ideal_aperture": aperture(k),
                       "reached_fraction": counts[k] / aperture(k)} for k in cuts]
    growth = []
    for first, last in ((1976, 3952), (3952, LAST)):
        ideal_first, ideal_last = aperture(first), aperture(last)
        growth.append({
            "versions": [first, last],
            "measured_count_exponent": log(counts[last] / counts[first], 2),
            "ideal_count_exponent": log(ideal_last / ideal_first, 2),
            "measured_mean_log_radius_rate_per_version": radius_rate(counts[first], counts[last], last - first),
            "ideal_mean_log_radius_rate_per_version": radius_rate(ideal_first, ideal_last, last - first),
            "mean_rate_contribution_from_reach_fraction_change": radius_rate(
                counts[first] / ideal_first, counts[last] / ideal_last, last - first),
        })
    training = 3952
    constant_coverage_prediction = aperture(LAST) * counts[training] / aperture(training)

    reference = postdictions()
    vacuum = reference["conditional_vacuum"]
    dust = reference["conditional_dust_history"]
    h_s = float(vacuum["H_Lambda_per_second"])
    h = float(vacuum["H_Lambda_km_s_Mpc"])
    matter_ratio = float(dust["matter_to_vacuum_ratio_at_a1"])
    z_samples = (0, float(dust["acceleration_transition_redshift"]), 1, 2)
    proper_ages = (1, 5, 10, float(dust["comoving_age_at_a1_Gyr"]), 20, 30, 50)
    z_curve = [{"redshift": z, "H_km_s_Mpc": h * sqrt(1 + matter_ratio * (1 + z)**3)}
               for z in z_samples]
    clock_curve = [{"age_from_dust_a0_Gyr": age,
                    "vacuum_H_km_s_Mpc": h,
                    "dust_plus_vacuum_H_km_s_Mpc": h / tanh(1.5 * h_s * float(GYR) * age)}
                   for age in proper_ages]
    require(abs(clock_curve[3]["dust_plus_vacuum_H_km_s_Mpc"] - z_curve[0]["H_km_s_Mpc"]) < 1e-12,
            "Redshift and clock branches disagree at a=1")

    # Supplying this duration is a scale control, so the result does not attach it to the journal.
    trial_h_dt = h_s * LAST * PLANCK_TIME_SECONDS
    # For small x, [(1-exp(-x))/x]^2 - 1 = -x + 7x^2/12 + O(x^3).
    selection_examples = [
        {"H_times_elapsed": x, "emission_slice_area_ratio_vs_flat": (-expm1(-x) / x)**2,
         "reception_slice_area_ratio_vs_flat": (expm1(x) / x)**2}
        for x in (0.001, 0.01, 0.1, 1.0)
    ]
    return {
        "release": central["release"], "receiver": central["observer_native_address"],
        "manifest_sha256": central["runs"][-1]["manifest_sha256"],
        "central_series_sha256": digest(data), "aperture_counting_unit": "equal weight per origin",
        "selected_versions": count_readings, "doubling_windows": growth,
        "last_certified_single_version_log_radius_rate": {
            "versions": [LAST - 1, LAST],
            "measured": radius_rate(counts[LAST - 1], counts[LAST], 1),
            "ideal": radius_rate(aperture(LAST - 1), aperture(LAST), 1),
        },
        "held_out_constant_reach_fraction_control": {
            "anchor_version": training, "test_version": LAST,
            "predicted_origins": constant_coverage_prediction,
            "measured_origins": counts[LAST],
            "fractional_error": constant_coverage_prediction / counts[LAST] - 1,
        },
        "ideal_continuation": {
            "future_version": FUTURE, "ideal_aperture": aperture(FUTURE),
            "assumed_constant_reach_count_from_last_certificate": aperture(FUTURE) * counts[LAST] / aperture(LAST),
            "ideal_mean_log_radius_rate_per_version": radius_rate(aperture(LAST), aperture(FUTURE), LAST),
        },
        "physical_branches": {
            "reference": "Calibrated whole-horizon identity and positive, flat FLRW expansion.",
            "H_lambda_km_s_Mpc": h, "Lambda_m_minus_2": float(vacuum["Lambda_m_minus_2"]),
            "matter_fraction_at_a1": float(dust["matter_fraction_at_a1"]),
            "dust_plus_vacuum_by_redshift": z_curve,
            "proper_clock_history": clock_curve,
        },
        "selection_geometry_control": {
            "assumptions": "A prompt common emission slice, physical null propagation and homogeneous "
                           "areal source density for the count. The two area ratios describe different "
                           "proper radii on different FLRW time slices.",
            "for_H_times_elapsed": selection_examples,
            "illustrative_one_planck_time_per_version_seconds": PLANCK_TIME_SECONDS,
            "illustrative_H_times_elapsed_at_last_version": trial_h_dt,
            "illustrative_emission_area_correction_leading_order": -trial_h_dt,
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "predictions.json")
    args = parser.parse_args()
    args.output.write_text(json.dumps(compare(), indent=2, allow_nan=False) + "\n")
