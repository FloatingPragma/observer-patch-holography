"""Extract a compact replay input from the exact exposed Row 9 model tapes."""

import argparse
from hashlib import sha256
import json
from math import fsum
from pathlib import Path


HERE = Path(__file__).resolve().parent
SHORT = (
    "snapshot/model/candidate_laws/interval_echo/openwave/"
    "row_20_electric/guard_echo/short/results.json"
)
ARMS = ("excited_parent", "cold_parent", "cut_restored_at_detector", "injected_bath_on_cut")
PROBE = "8/31:8:X"
STOCK = "connected_bath_with_first_link_cut"
PRODUCT = "isolated_exchange_product"
CLOCKS = {
    "antecedent": "antecedent_label",
    "all_positive": "all_positive_diagonal_fourier_bins_below_parent_threshold",
}


def get(path):
    content = path.read_bytes()
    return json.loads(content), sha256(content).hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def scope_bank(bank, parent_index, far_index):
    model = bank["computed_probability_centers"][parent_index][far_index]
    drawn = bank["counts_from_algebraic_law"][parent_index][far_index]
    return {
        "charge_model_weights": [fsum(p for exit_pair in q for p in exit_pair) for q in model],
        "charge_simulated_counts": [sum(k for exit_pair in q for k in exit_pair) for q in drawn],
        "neutral_clock_vacuum_probe_return_model_weight": model[1][0][0],
        "neutral_clock_vacuum_probe_return_simulated_count": drawn[1][0][0],
        "charged_vacuum_model_weights": [fsum(model[q][0]) for q in (0, 2)],
        "charged_vacuum_simulated_counts": [sum(drawn[q][0]) for q in (0, 2)],
        "sampling_grid_l1": bank["signed_roundoff_and_probability_difference_l1"],
    }


def parent_preparation(row):
    source, source_digest = get(row / SHORT)
    meter, meter_digest = get(row / "parent_preparation/records.json")
    check(meter["input_sha256"] == source_digest, "Different parent-preparation source")
    panels = {}
    for length, panel in source["panels"]["1"]["finite_guide_records"].items():
        energy = panel["ordinary_energy"]
        arms = {}
        for name in ("parent", "cold", "source_cut"):
            observed = panel["arms"][name]["parent_and_aperture_rows"][0]
            check(observed["parent_read"] == 1, "Lost the lower-parent final read")
            vacuum = observed["complete_postclock_vacuum_record"]
            arms[name] = {
                key: vacuum[key] for key in (
                    "untouched_one_excitation_clock_then_vacuum_weight",
                    "no_light_single_mode_physical_vacuum_tag_upper",
                )
            }
        panels[length] = {
            "arms": arms,
            "ordinary_mode_energy": energy["ordinary_one_mode_minus_vacuum"],
            "isolated_parent_energy": energy["isolated_parent_mean_energy"],
        }
    return {
        "vacuum_record_source_sha256": source_digest,
        "parent_meter_source_sha256": meter_digest,
        "native_meter": meter["native_parent_meter"],
        "panels": panels,
    }


def anchor_banks(tape, n, duty):
    source = tape["length_panels"][n]["calendars"][duty]
    observer_clock = source["observer_clock"]
    return {
        "period": source["native_source"]["full_period_exchange_units"],
        "independent_parent_clock_simulated_return_counts": [
            bank["counts_from_algebraic_law"][0] for bank in observer_clock["draws"]
        ],
    }


def aperture_banks(panel, full):
    source = panel["aperture"]
    standards = panel["standards"]
    energy = panel["ordinary_energy_comparison"]
    stock = {}
    for name, arm in panel["arm_records"].items():
        ban = arm["banks"]
        data = {"lower": scope_bank(ban["parent_only"][PROBE], 0, 0)}
        if full:
            data["neither"] = scope_bank(ban["neither"][PROBE], 0, 0)
            data["far_upper"] = scope_bank(ban["both"][PROBE], 0, 1)
            if name == "excited_parent":
                data["far_lower"] = scope_bank(ban["both"][PROBE], 0, 0)
        stock[name] = {
            "physical_amplitude_error": arm["physical_hilbert_amplitude_allowance"],
            "reads": data,
        }
    far = standards["far_high_on_independently_prepared_light_mode"]
    return {
        "opening": source["zero_charge_opening_amplitude_allowance"],
        "brightness": source["certified_off_light_one_mode_annihilator_bound"],
        "positive_light_lines": source["positive_calibrated_phase_lines_below_threshold"],
        "ordinary_energy": {
            key: energy[key] for key in (
                "center", "mode_residual", "separation_from_other_rotations",
            )
        },
        "signed_clock_reference_counts": {
            q: bank["counts_from_algebraic_law"][0] for q, bank in
            standards["signed_same_clock_acceptance_at_independently_enrolled_line"].items()
        },
        "handoff_simulated_return_counts": [
            standards[f"{name}_one_period_handoff"]["counts_from_algebraic_law"][0]
            for name in ("native", "severed")
        ],
        "far_upper_on_prepared_light_reference": None if far is None else {
            "model_weight": far["counts"]["computed_probability_centers"][0],
            "simulated_count": far["counts"]["counts_from_algebraic_law"][0],
        },
        "arms": stock,
    }


def aperture_cases(tapes):
    return {
        hold: {
            n: {
                duty: {
                    "calendar": anchor_banks(tape, n, duty),
                    "mouths": {
                        width: aperture_banks(panel, full=duty == "1")
                        for width, panel in source["apertures"].items()
                    },
                }
                for duty, source in row["calendars"].items()
            }
            for n, row in tape["length_panels"].items()
        }
        for hold, tape in tapes.items()
    }


def sensitivity_case(auxiliary, source, width):
    aperture = source["apertures"][width]
    prep = source["native_source"]["calibrated_reservoir_and_its_inverse"][
        "inverse_operator_rounding_allowance"
    ]
    expected_label = aperture["aperture"]["clock_label_radians"]
    labels = None
    results = {}
    for name in ARMS:
        read = auxiliary["arms"][name]["readings"]["lower_parent"]
        read_labels = read["included_frequency_labels"]
        check(labels is None or labels == read_labels, "Arms use different Fourier outcomes")
        labels = read_labels
        width_native = aperture["arm_records"][name]
        check(width_native["preparation"] == STOCK, "Mismatched stock used for error budget")
        bank = read["merged_charge_clock_and_vacuum_bank"]
        results[name] = {
            "merged_charge_clock_vacuum_model_weights": bank,
            "clock_and_vacuum_by_label_and_charge": read[
                "clock_and_vacuum_per_original_start_by_label"
            ],
            "off_light_mode_amplitude_upper": read["brightness_operator_amplitude_upper"],
            "original_stock_physical_amplitude_error": width_native[
                "physical_hilbert_amplitude_allowance"
            ],
        }
    return {
        "opening_amplitude_error": aperture["aperture"]["zero_charge_opening_amplitude_allowance"],
        "connected_stock_preparation_amplitude_error": prep,
        "native_parent_gap_times_period": source["native_source"][
            "native_parent_and_period_bench"
        ]["parent_ordinary_gap_times_full_period"],
        "antecedent_label": expected_label,
        "included_frequency_labels": labels,
        "arms": results,
    }


def sensitivity_cases(raw, tapes):
    check(raw["stock_options"] == [STOCK, PRODUCT], "Missing stock alternative")
    return {
        length: {
            hold: {
                stock: {
                    width: {
                        method: sensitivity_case(
                            clocks[name], tapes[hold]["length_panels"][length]["calendars"]["1"],
                            width,
                        )
                        for method, name in CLOCKS.items()
                    }
                    for width, clocks in widths.items()
                }
                for stock, widths in stock_panels.items()
            }
            for hold, stock_panels in case["comparison_holds"].items()
        }
        for length, case in raw["panels"].items()
    }


def extract(row, paths):
    dev, dev_digest = get(row / "confirmation/development.json")
    check(dev["registrations_or_held_banks"] == [], "This extractor uses exposed inputs only")
    tapes = {}
    tape_digests = {}
    for tag, path in paths.items():
        tapes[tag], tape_digests[tag] = get(path)
        check(
            tape_digests[tag] == dev["regeneration"][tag]["complete_tape_sha256"],
            f"{tag} differs from the frozen exposed tape",
        )
    sensitivity = tapes.pop("sensitivity")
    first = tapes["4"]
    check(all(t["scope"] == "development" and t["public_registration"] is None
              for t in tapes.values()), "This extractor uses exposed tapes only")
    check(
        all(t["outcome_index"] == first["outcome_index"]
            and t["shot_budget_per_event_bank"] == first["shot_budget_per_event_bank"]
            and t["confidence_family_upper_limit"] == first["confidence_family_upper_limit"]
            for t in tapes.values()),
        "Tape observer alphabets differ",
    )
    check(first["outcome_index"] == dev["raw_counts_scope"]["index_axes"],
          "Tape and compact development note differ on observation ordering")
    return {
        "schema": 1,
        "scope": "exposed finite-model calculations and simulated count records",
        "source_digests": {"development": dev_digest, **tape_digests},
        "shot_budget": first["shot_budget_per_event_bank"],
        "confidence_family_limit": first["confidence_family_upper_limit"],
        "outcome_index": first["outcome_index"],
        "heralded_parent": parent_preparation(row),
        "clock_stock_comparisons": sensitivity_cases(sensitivity, tapes),
        "aperture_comparisons": aperture_cases(tapes),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("development_4_tape", type=Path)
    parser.add_argument("development_9_tape", type=Path)
    parser.add_argument("clock_sensitivity_tape", type=Path)
    parser.add_argument("--row", type=Path, default=HERE.parent)
    args = parser.parse_args()
    paths = {"4": args.development_4_tape, "9": args.development_9_tape,
             "sensitivity": args.clock_sensitivity_tape}
    print(json.dumps(extract(args.row, paths), separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
