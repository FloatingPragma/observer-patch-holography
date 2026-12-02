"""Recover a localized rest-frame energy from two calibrated ball modular readings.

Exact finite instrument calibration. Radii use one common proper length L,
energy differences use hbar*c/L, and the reported cap observable is Delta<K>/pi.
"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def cap(profile, radius):
    """Read a finite signed sum: each cell contributes its integrated excess energy."""
    return sum((radius**2 - r**2) * energy / radius for r, energy in profile if r <= radius)


def infer(first, second):
    """Infer both total energy and radial second moment using only two readings."""
    r1, k1 = first
    r2, k2 = second
    require(0 < r1 < r2, "Require ordered positive proper radii")
    energy = (r2*k2-r1*k1)/(r2**2-r1**2)
    return energy, r1**2*energy-r1*k1


def calibration():
    radii = tuple(map(F, (2, 3, 5)))
    # Signed, blank-subtracted and volume-integrated values on three shells.
    # Several cells at one radius may be combined without changing the reading.
    profile = [(F(0), F(1)), (F(1), F(3)), (F(3, 2), F(-1))]
    readings = [cap(profile, r) for r in radii]
    energy, moment = infer(*zip(radii[:2], readings[:2], strict=True))
    require(energy == sum(v for _, v in profile) and moment == sum(r*r*v for r, v in profile),
            "Inference failed for the extended signed source")
    r1, r2, r3 = radii
    predicted = (r3*r3*energy-moment)/r3
    require(predicted == readings[2], "Held-out calibration failed")
    point = cap([(F(0), energy)], r3)
    require(point != predicted, "Second moment was not exercised")

    # A shell between the second and third radii is invisible to the fit.
    extended = profile + [(F(4), F(2))]
    extended_reads = [cap(extended, r) for r in radii]
    require(extended_reads[:2] == readings[:2] and extended_reads[2]-predicted == F(18, 5),
            "Exterior-source control failed")
    # A boundary contribution proportional to R is exactly degenerate with E.
    offset = F(1, 2)
    biased = [k+offset*r for r, k in zip(radii, readings, strict=True)]
    biased_e, biased_m = infer(*zip(radii[:2], biased[:2], strict=True))
    require(biased_e == energy+offset and biased_m == moment
            and (r3*r3*biased_e-biased_m)/r3 == biased[2], "Boundary ambiguity failed")
    # Treat length calibration as independent: doubling all radii at fixed cap
    # readings halves the inferred physical energy for the SAME fixed energy unit.
    doubled_e, _ = infer((2*r1, readings[0]), (2*r2, readings[1]))
    require(doubled_e == energy/2, "Length-scale ambiguity failed")

    error = F(1, 100)  # absolute error in each k = Delta<K>/pi at fixed radii
    energy_error = (r1+r2)*error/(r2*r2-r1*r1)
    slope = (r3*r3-r1*r1)/(r2*r2-r1*r1)
    prediction_error = (abs(1-slope)*r1+slope*r2)*error/r3
    for sign1 in (-1, 1):
        for sign2 in (-1, 1):
            e, m = infer((r1, readings[0]+sign1*error), (r2, readings[1]+sign2*error))
            require(abs(e-energy) <= energy_error
                    and abs((r3*r3*e-m)/r3-predicted) <= prediction_error,
                    "Failed independent bound at an error-box vertex")
    return {
        "signed_excess_by_radius": [[str(r), str(e)] for r, e in profile],
        "proper_radii_in_L": list(map(str, radii)), "first_two_cap_readings": list(map(str, readings[:2])),
        "inferred_energy_in_hbar_c_over_L": str(energy), "inferred_second_moment": str(moment),
        "third_predicted": str(predicted), "third_direct_kernel_reading": str(readings[2]),
        "third_for_point_source_of_same_total_energy": str(point),
        "exterior_shell_at_four_L_with_energy_two": {
            "first_two_readings": list(map(str, extended_reads[:2])), "third": str(extended_reads[2]),
            "third_minus_prediction": str(extended_reads[2]-predicted)},
        "linear_boundary_term_k_extra_R_over_two": {
            "inferred_energy": str(biased_e), "passes_third_radius": True},
        "double_all_measured_lengths_at_fixed_cap_readings": {"inferred_energy": str(doubled_e)},
        "absolute_meter_error_at_fixed_radii": {
            "each_cap_reading": str(error), "inferred_energy_bound": str(energy_error),
            "third_prediction_bound_from_first_two": str(prediction_error),
            "bound_including_third_reading": str(prediction_error+error)},
    }


def candidate_inputs():
    files = [HERE / "core-bookings.json", LAW / "v3/spacetime/range-native.json",
             LAW / "v3/clocks/frequency-transfer.json", LAW / "v3/spacetime/rank-attachment.json"]
    material, ranging, clocks, frame = [json.loads(f.read_bytes()) for f in files]
    require(material["level"] == 202 and len(material["selected_pairs"]) == 2
            and ranging["observer_offset"] == frame["observer_offset"] == material["center_offset"]
            and clocks["target"]["carrier"] == "level202_r3000", "Mismatched calibration domains")
    return {
        "source_sha256": {str(f.relative_to(LAW)): sha256(f.read_bytes()).hexdigest() for f in files},
        "tagged_pair_offsets": [p["endpoints"] for p in material["selected_pairs"]],
        "central_receiver_offset": ranging["observer_offset"],
        "central_range_record_has_own_hand": ranging["center_hand_clicks_or_material_readings_present"],
        "booked_hand_turns_per_pulse_level10_reference": clocks["reference"]["cycles_per_booked_pi_over_6_pulse"],
        "level202_tested_clock_quadratures": clocks["target"]["tested_quadratures"],
        "independent_hand_frequency_Hz": clocks["absolute_calibration"]["independent_physical_frequency_on_these_records"],
        "source_rest_frame_proper_ball_radii": None, "source_minus_blank_modular_readings": None,
        "source_rest_energy": None,
        "scope": "The named receipts locate two births, compare native routes and test a booked clock. They do not give regional modular readings or a common set of physically ranged rest-frame balls around either tagged endpoint.",
    }


def local_reference():
    """Compare two readable groupings of the same seven equally likely preparations."""
    herald_path = HERE / "herald.json"
    herald = json.loads(herald_path.read_bytes())
    require(herald["input_receipt_sha256"] == sha256((HERE / "core-bookings.json").read_bytes()).hexdigest(),
            "Unmatched endpoint preparations")
    require(herald["outcome_order"] == ["lower", "upper", "outside"]
            and herald["arms"]["formed"]["one_pair_joint_probability"] ==
            [["0", "1/2", "0"], ["1/2", "0", "0"], ["0", "0", "0"]],
            "Unexpected tagged release law")
    # The unconditioned native preparation has weights 1:5:1 for its sharp
    # loads. Its held five-level single has local marginal I/5. The weak
    # aperture can distinguish both weak components from the three colours.
    labels = ("vacancy", "colour", "colour", "colour", "upper", "lower", "double")
    load = ("vacancy", "single", "single", "single", "single", "single", "double")
    results = {}
    for name, records in (("sharp_load", load), ("load_and_weak_aperture", labels)):
        reference = {v: F(records.count(v), len(records)) for v in dict.fromkeys(records)}
        # For definite records a, b, K(a)-K(b) = log(tau(b)/tau(a)).
        blank, upper, lower = (records[labels.index(v)] for v in ("vacancy", "upper", "lower"))
        results[name] = {
            "reference_probabilities": {k: str(p) for k, p in reference.items()},
            "exp_of_lower_minus_vacancy_score": str(reference[blank] / reference[lower]),
            "exp_of_lower_minus_upper_score": str(reference[upper] / reference[lower]),
        }
    require(results["sharp_load"]["exp_of_lower_minus_vacancy_score"] == "1/5"
            and results["load_and_weak_aperture"]["exp_of_lower_minus_vacancy_score"] == "1",
            "Resolution control lost the single-stock degeneracy")
    return {
        "herald_receipt_sha256": sha256(herald_path.read_bytes()).hexdigest(),
        "panels": results,
        "scope": "Exact local scores for the tagged release outcomes and a prepared vacant stock, using the unconditioned native site preparation as the common calibration ensemble. The comparison changes only which readings observers group together. This reference ensemble is not an independently identified physical vacuum on an enclosing ball.",
    }


def run():
    return {
        "observable": "For each proper rest-frame ball x=R/L with a faithful reference tau_R, read k_x = (candidate minus blank expectation of -log tau_R, after measured central and boundary terms)/pi.",
        "units": "x and s=r/L use the same independent proper ruler. e_i = (integrated rest-frame excess energy in cell i) * L/(hbar*c). The finite normalized kernel is k_x = sum((x*x-s_i*s_i)*e_i/x for s_i <= x). Dimensional energy equals (hbar*c/L) times the inferred dimensionless sum.",
        "assumptions": "Same reference construction, common clock rest slice, concentric balls, fixed localized stock, matching support and complete signed stress including fields. The local normalized stress kernel must describe the independently measured cap observable, exactly or with controlled finite, geometric, collar and refinement errors. A first-law entropy derivative at a faithful reference applies only to linear response. A finite entropy difference alone is not its modular-energy change.",
        "calibration_scope": "Synthetic finite kernel fixture with rational signed source energies. The third direct reading is evaluated from the fixture. It is not an observer count or an independently measured candidate energy.",
        "calibration": calibration(), "level202_receipts": candidate_inputs(),
        "local_reference_resolution_control": local_reference(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    serial = json.dumps(run(), indent=2) + "\n"
    if cli.parse_args().verify:
        require(serial == (HERE / "cap-energy.json").read_text(), "Different cap-energy receipt")
    else:
        print(serial, end="")
