"""Make the reviewable Row 9 digest, retaining all panel outcomes and signed charges."""

import argparse
import gzip
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

from verify import verify


TERMINALS = (slice(None, -1, 2), slice(1, -1, 2), slice(-1, None))
MAX_CLOCK = 2**19


def collapsed_record(bank):
    """Reduce timing labels only, retaining both parents and all signs and ports."""
    joined = []
    for parent in bank["counts_from_algebraic_law"]:
        q_rows = []
        for q in parent[0]:
            q_rows.append([
                [sum(ports[probe] for ports in q[terminal]) for probe in (0, 1)]
                for terminal in TERMINALS
            ])
        joined.append(q_rows)
    return joined


def dyadic_domain(data, shape, chosen, n):
    # This study's eligible panels each have exactly one light line. Its
    # nearest-bin coupling bounds are independent of M once inside the window.
    low, high = (
        shape["all_offsets_light_amplitude_lower"],
        shape["all_offsets_light_amplitude_upper"],
    )
    starting_bright = shape["all_offsets_off_band_amplitude_bound"]
    starting_clock = shape["full_controlled_clock_operator_allowance"]
    window = "actual_full_band_event_lower_and_upper_at_all_clock_origins"
    statements = {}
    labels = chosen
    while labels <= MAX_CLOCK:
        bright = (pi / (labels * data["gap"]))**4 * sqrt(
            1 + data["gap"] * labels / (14 * pi)
        )
        absolute_clock = 8 * (labels - 1) * (2 * n + 4) * 2e-13
        endpoints = {}
        for arm, v in data["entry"]["arms"].items():
            p_mode = sqrt(v["joint_low_single_mode_word_from_compiled_analyzer"])
            p_branch = sqrt(v["lower_parent_branch_probability"])
            effort = v["contamination_and_physical_amplitude_allowance"]
            effort += p_branch * (bright - starting_bright) + absolute_clock - starting_clock
            endpoints[arm] = [max(0, p_mode * low - effort)**2,
                              min(1, (p_mode * high + effort)**2)]
            if labels == chosen:
                assert all(abs(a - b) < 1e-12
                           for a, b in zip(endpoints[arm], v[window], strict=True))
        statements[str(labels)] = endpoints["excited_parent"][0] - max(
            endpoints[k][1] for k in ("cold_parent", "cut_restored_at_detector")
        )
        labels *= 2
    return statements


def reduce(document, compressed, data):
    bank_count, max_error, _ = verify(document)
    rows = {}
    for n, panel in document["panels"].items():
        if "geometry_refusal" in panel:
            rows[n] = panel
            continue
        size = rows[n] = {}
        for duty, setting in panel.items():
            phase = setting["spectrum_from_independent_pulses"]
            clock_rule = setting["calibrated_resolution_rule"]
            parent_phase = setting["parent_calibration"]["parent_phase_interval"]
            rows_by_hold = {}
            for hold, study in setting["holds"].items():
                rows_by_hold[hold] = {}
                for stock, exposure in study.items():
                    uniform = None if not clock_rule else {
                        width: {
                            "all_origins": summary,
                            "all_origins_lower_excess_across_dyadic_resolutions": dyadic_domain(
                                {"gap": clock_rule["certified_first_bright_gap"], "entry": summary},
                                setting["all_origins_at_resolved_clock"],
                                setting["matched_clock_resolution"],
                                int(n),
                            ),
                        }
                        for width, summary in exposure["all_origins"].items()
                    }
                    rows_by_hold[hold][stock] = {
                        "all_origins": uniform,
                        "complete_scope_comparisons": {
                            key: {
                                width: {
                                    "eligible_bin_count": len(cell["selected_full_diagonal_labels"]),
                                    "computed_and_synthetic_excesses": cell["lower_source_excesses"],
                                    "signed_clock_standards": cell["independent_same_clock_signed_references"],
                                    "regional_charge_rates": cell["joint_aperture_charge_rates_on_hot_arm"],
                                    "direct_analyzer_cross_check_max_error": cell["independent_rank_one_replay_max_error"],
                                    "hot_cold_cut_injected_same_event_counts_with_bins_merged": {
                                        arm: collapsed_record(v["record_by_read"]["parent_only"])
                                        for arm, v in cell["raw_records_by_arm"].items()
                                    },
                                }
                                for width, cell in case.items()
                            }
                            for key, case in exposure["clock_banks"].items()
                        },
                    }
            size[duty] = {
                "clock_resolution_rule": clock_rule,
                "ordinary_energy_intervals": phase["ordinary_energy_standards"]["ordinary_energy_intervals"],
                "phase_enclosure": phase,
                "parent_phase_interval": parent_phase,
                "ordinary_parent_light_cutoff": phase["lower_and_upper_parent_cutoff_phase"][0]
                / setting["duration_in_exchange_units"],
                "same_charge_and_motion_standard": setting["motion_liveness_and_independent_injections"],
                "uniform_clock_certificate": setting["all_origins_at_resolved_clock"],
                "holds": rows_by_hold,
            }
    return {
        "scope": document["scope"],
        "raw_receipt_reconstruction": {
            "command": "run.py --output /tmp/row09-full-band.json.gz",
            "compressed_bytes": len(compressed),
            "compressed_sha256": sha256(compressed).hexdigest(),
            "decompressed_sha256": sha256(data).hexdigest(),
            "source_digests": document["source_digests"],
        },
        "ensemble_labels": document["parent_and_far_axis_words"]["parent_only"][0],
        "charge_words": document["charge_axis_words"],
        "terminals_after_merging_bins": ["clock_and_vacuum", "clock_without_vacuum", "outside"],
        "probe_ports": ["20", "02"],
        "verified_complete_original_banks": bank_count,
        "synthetic_denominator_per_bank": document["count_budget_per_original_bank"],
        "maximum_l1_sampling_roundoff": max_error,
        "all_signed_probe_calibration": document["active_charge_axes"],
        "explicit_native_energy_oracle": document["independent_full_native_energy_oracle"],
        "panels": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("full_tape", type=Path)
    parser.add_argument("digest_output", type=Path)
    args = parser.parse_args()
    packed = args.full_tape.read_bytes()
    raw = gzip.decompress(packed)
    condensed = reduce(json.loads(raw), packed, raw)
    with args.digest_output.open("x") as out:
        out.write(json.dumps(condensed, separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
