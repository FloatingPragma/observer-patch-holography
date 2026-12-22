"""Infer one incident light contribution from every label of the same full clock."""

import argparse
import gzip
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import sys

from scipy.special import betaincinv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calibrate import calibrate  # noqa: E402


ARMS = (
    "excited_parent",
    "cold_parent",
    "cut_restored_at_detector",
    "injected_bath_on_cut",
)
SHOTS = 2**32
TAIL = 0.01 / (2 * 400_000)
PROB_SLACK = 2e-11


def count_interval(k, numerical):
    if not 0 <= k <= SHOTS or not 0 <= numerical <= PROB_SLACK:
        raise ValueError("Count or grid discrepancy outside the declared range")
    lo = betaincinv(k, SHOTS - k + 1, TAIL) if k else 0.0
    hi = betaincinv(k + 1, SHOTS - k, 1 - TAIL) if k < SHOTS else 1.0
    return [
        max(0.0, float(lo) - numerical - PROB_SLACK),
        min(1.0, float(hi) + numerical + PROB_SLACK),
    ]


def branch(tape, rows, opening, apparatus_error, parent_read):
    bank = tape["count_banks"][parent_read]
    counts = bank["counts_from_algebraic_law"]
    signs = 2 if parent_read == "parent_only" else 1
    if (
        len(counts) != signs
        or any(len(p) != 3 for p in counts)
        or any(len(q) != 2 * len(rows) + 1 for p in counts for q in p)
        or any(type(c) is not int or c < 0 for p in counts for q in p for c in q)
        or sum(c for p in counts for q in p for c in q) != SHOTS
    ):
        raise ValueError("Invalid parent, signed-charge or clock census")
    numerical = bank["signed_roundoff_and_probability_difference_l1"]
    parent = count_interval(sum(sum(q) for q in counts[0]), numerical)
    amplitude = [0.0, sqrt(parent[1])]
    observed = []
    for i, row in enumerate(rows):
        k = counts[0][1][
            2 * i
        ]  # lower parent (or omitted), balanced charge, vacuum, bin j
        p = count_interval(k, numerical)
        error = (
            sqrt(parent[1]) * (row["bright_response_upper"] + opening)
            + apparatus_error
            + 2e-12
        )
        f_lo, f_hi = row["light_response"]
        lower = max(0.0, sqrt(p[0]) - error) / f_hi if f_hi > 0 else 0.0
        upper = (sqrt(p[1]) + error) / f_lo if f_lo > 0 else 1.0
        amplitude = [max(amplitude[0], lower), min(amplitude[1], upper)]
        observed.append(
            {
                "bin": row["bin"],
                "balanced_vacuum_count": k,
                "amplitude_error_upper": error,
                "observed_probability": p,
            }
        )
    if amplitude[0] > amplitude[1] + 1e-14:
        raise ValueError(
            "The independent labels give disjoint incident-amplitude intervals"
        )
    # Distinct final diagonal clock labels are orthogonal records on one instrument.
    low = amplitude[0] ** 2 * sum(row["light_response"][0] ** 2 for row in rows)
    high = amplitude[1] ** 2 * sum(row["light_response"][1] ** 2 for row in rows)
    return {
        "complete_original_launches": SHOTS,
        "parent_branch_interval": parent,
        "common_amplitude_interval": amplitude,
        "bin_records": observed,
        "full_band_light_interval": [max(0.0, low - 2e-13), min(1.0, high + 2e-13)],
    }


def panel(group, rows, opening, herald_allowance, read):
    arms = {}
    for name in ARMS:
        tape = group["common_tape_per_arm"][name]
        arms[name] = branch(tape, rows, opening, tape["amplitude_allowance"], read)
    lower = arms["excited_parent"]["full_band_light_interval"][0]
    background = max(arms[name]["full_band_light_interval"][1] for name in ARMS[1:3])
    excess = lower - background
    return {
        "arms": arms,
        "hot_minus_largest_control_lower": excess,
        "lower_per_original_rail_and_exchange_launch": excess / 2
        - 2 * herald_allowance,
    }


def read(packet):
    tape_path = packet / "clock_resolution/results.json.gz"
    meter_path = packet / "parent_preparation/records.json"
    source = json.loads(gzip.decompress(tape_path.read_bytes()))
    meter = json.loads(meter_path.read_bytes())
    if (
        source["simulated_launches_per_original_bank"] != SHOTS
        or source["raw_charges"] != [-2, 0, 2]
        or source["raw_parent_words"]
        != {"parent_only": [1, -1], "omitted_parent": [None]}
    ):
        raise ValueError("Incompatible recorded alphabet or trial denominator")
    allowance = meter["native_parent_meter"][
        "per_exchange_and_later_event_probability_allowance"
    ]
    result = {}
    successes = []
    omitted = []
    for n, tape in source["panels"].items():
        calibration = calibrate(int(n), tape["parent_clock"]["parent_phase_interval"])
        bins = calibration["bins"]
        if [r["bin"] for r in bins] != tape["full_positive_diagonal_bins"]:
            raise ValueError(
                "The independently derived clock labels disagree with the tape"
            )
        energy = meter["exposed_lengths"][n]
        if (
            not 0
            < energy["ordinary_mode_energy"]
            < energy["one_tenth_isolated_parent_energy"]
        ):
            raise ValueError(
                "Phase-selected line fails the ordinary cycle energy measurement"
            )
        cases = []
        for width, mouth in tape["apertures"].items():
            # The balanced opening has survival sqrt(1-physical_transfer).
            x = mouth["native_aperture"]["physical_transfer"]
            opening = x / (1 + sqrt(1 - x)) + 2e-12
            for hold, settings in mouth["holds"].items():
                for stock, group in settings.items():
                    readouts = {
                        k: panel(group, bins, opening, allowance, k)
                        for k in ("parent_only", "omitted_parent")
                    }
                    cases.append(
                        {
                            "mouth_dimers": int(width),
                            "periods_per_dimer": int(hold),
                            "bath": stock,
                            "readouts": readouts,
                        }
                    )
                    successes.append(
                        readouts["parent_only"][
                            "lower_per_original_rail_and_exchange_launch"
                        ]
                    )
                    omitted.append(
                        readouts["omitted_parent"]["hot_minus_largest_control_lower"]
                    )
        result[n] = {
            "calibration": calibration,
            "ordinary_mode_energy": energy["ordinary_mode_energy"],
            "ordinary_energy_cutoff": energy["one_tenth_isolated_parent_energy"],
            "cases": cases,
        }
    if len(successes) != 16:
        raise ValueError("The exposed mouth, wait or stock inventory is incomplete")
    return {
        "scope": "Reanalysis of all positive eligible diagonal clock labels on exposed simulations",
        "input_sha256": {
            p.relative_to(packet).as_posix(): sha256(p.read_bytes()).hexdigest()
            for p in (tape_path, meter_path)
        },
        "simultaneous_count_confidence": 0.99,
        "shots_per_arm": SHOTS,
        "per_herald_sign_probability_allowance": allowance,
        "lengths": result,
        "minimum_heralded_excess": min(successes),
        "largest_omitted_parent_lower": max(omitted),
        "all_16_heralded_lower_bounds_positive": all(x > 0 for x in successes),
        "all_16_omitted_parent_lower_bounds_nonpositive": all(x <= 0 for x in omitted),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--packet", type=Path, default=HERE.parent)
    cli.add_argument("--output", type=Path)
    args = cli.parse_args()
    output = read(args.packet.resolve())
    if args.output:
        args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    for n, values in output["lengths"].items():
        for c in values["cases"]:
            print(
                n,
                c["mouth_dimers"],
                c["periods_per_dimer"],
                c["bath"],
                "%+.9g"
                % c["readouts"]["parent_only"][
                    "lower_per_original_rail_and_exchange_launch"
                ],
            )
    raise SystemExit(
        0
        if output["all_16_heralded_lower_bounds_positive"]
        and output["all_16_omitted_parent_lower_bounds_nonpositive"]
        else 1
    )
