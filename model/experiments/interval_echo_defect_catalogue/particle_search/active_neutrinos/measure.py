"""Resolve the two lowest neutral guide modes against the same parent and controls."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from math import acos, sqrt
from pathlib import Path

import mpmath as mp
import numpy as np

from model.candidate_laws.interval_echo.openwave.row_09_neutral.critical_emission import (
    apparatus,
)
from model.candidate_laws.interval_echo.openwave.row_09_neutral.critical_emission.cycle_energy import (
    measure as cycle,
)
from model.candidate_laws.interval_echo.openwave.row_20_electric import (
    experiment,
    schedule,
)
from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo import (
    verify,
)
from model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo.short import (
    mode_waves,
)
from model.candidate_laws.interval_echo.openwave.submission_preparation.row_09.full_band import calibrate, read

from .multiplicity import compare_multiplicities


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
PACKET = ROOT / "model/candidate_laws/interval_echo/openwave/submission_preparation/row_09"
TAPE = PACKET / "clock_resolution/results.json.gz"
HERALD = PACKET / "parent_preparation/records.json"
LIGHT = PACKET / "full_band/results.json"
BENCH = mode_waves.HERE / "results.json"
SEED = 914215


def mode_response(table, mode):
    """The calibrated annihilation row for a selected mode and its orthogonal complement."""
    return [
        {
            "bin": j,
            "light_response": response[mode],
            "bright_response_upper": max(
                x[1] for k, x in enumerate(response) if k != mode
            ),
        }
        for j, response in enumerate(table, 1)
    ]


def measure_emission(tape, light, allowance):
    calibration = light["calibration"]
    phases, _ = calibrate.phase_enclosures(len(calibration["positive_phase_centers"]))
    np.testing.assert_allclose(
        phases, calibration["positive_phase_centers"], rtol=0, atol=2e-14
    )
    radius = calibrate.PHASE_RADIUS
    cutoff = [value / 10 for value in tape["parent_clock"]["parent_phase_interval"]]
    assert phases[0] + radius < cutoff[0] < cutoff[1] < phases[1] - radius
    mp.iv.dps = 45
    labels = tape["full_positive_diagonal_bins"]
    assert labels == list(range(1, len(labels) + 1)) and len(labels) == 4
    step = 2 * mp.iv.pi / calibrate.CLOCK
    assert (labels[-1] * step).b < cutoff[0] and ((labels[-1] + 1) * step).a > cutoff[1]
    response = [
        [
            calibrate.clock_magnitude(2 * mp.iv.pi * j / calibrate.CLOCK, phi)
            for phi in phases
        ]
        for j in labels
    ]
    rows = [mode_response(response, k) for k in (0, 1)]
    cases = []
    for width, mouth in tape["apertures"].items():
        x = mouth["native_aperture"]["physical_transfer"]
        opening = x / (1 + sqrt(1 - x)) + 2e-12
        for hold, stocks in mouth["holds"].items():
            for stock, group in stocks.items():
                result = {
                    "mouth_dimers": int(width),
                    "periods_per_dimer": int(hold),
                    "bath": stock,
                }
                for k, bins in enumerate(rows, 1):
                    reads = {}
                    for context in ("parent_only", "omitted_parent"):
                        p = read.panel(group, bins, opening, allowance, context)
                        reads[context] = {
                            "four_label_weight_per_prepared_arm": {
                                name: rec["full_band_light_interval"]
                                for name, rec in p["arms"].items()
                            },
                            "hot_minus_largest_control_lower": p[
                                "hot_minus_largest_control_lower"
                            ],
                        }
                        if context == "parent_only":
                            reads[context]["excess_lower_per_original_launch"] = p[
                                "lower_per_original_rail_and_exchange_launch"
                            ]
                            edge = p["arms"]["excited_parent"]["bin_records"][-1]
                            if k == 2:
                                # Removing the second mode leaves exactly the
                                # off-target, opening and apparatus error row.
                                result["edge_without_second_mode"] = {
                                    "hot_joint_count": edge["balanced_vacuum_count"],
                                    "hot_probability_interval": edge[
                                        "observed_probability"
                                    ],
                                    "upper_if_second_mode_absent": edge[
                                        "amplitude_error_upper"
                                    ]
                                    ** 2,
                                }
                    result[f"mode_{k}"] = reads
                old = next(
                    c
                    for c in light["cases"]
                    if all(
                        c[key] == result[key]
                        for key in ("mouth_dimers", "periods_per_dimer", "bath")
                    )
                )
                expected = old["readouts"]["parent_only"][
                    "lower_per_original_rail_and_exchange_launch"
                ]
                assert (
                    abs(
                        result["mode_1"]["parent_only"][
                            "excess_lower_per_original_launch"
                        ]
                        - expected
                    )
                    < 1e-13
                )
                cases.append(result)
    assert len(cases) == 8
    return {
        "phase_cutoff_interval": cutoff,
        "phase_intervals_first_two": [[p - radius, p + radius] for p in phases[:2]],
        "four_labels": labels,
        "edge_label_response_by_mode": [r[-1]["light_response"] for r in rows],
        "edge_label_all_modes_other_than_second_upper": rows[1][-1][
            "bright_response_upper"
        ],
        "cases": cases,
    }


def second_mode_wave(n, duty, condition, full_angles, rng):
    """On separate calibration copies read three spatial contrasts and a Ramsey clock."""
    guide = apparatus.Guide(n, "native" if duty == "1" else "half", 1)
    vector = guide.modes[:, 1]
    vacuum = guide.c
    occupied = vacuum + 2 * np.imag(np.outer(vector, vector.conj()))
    center = n // 2
    shots = mode_waves.SHOTS
    counts, contrasts = [], []
    for i in range(center - 1, center + 2):
        draws = [
            int(rng.binomial(shots, (1 + cov[2 * i, 2 * center + 1]) / 2))
            for cov in (occupied, vacuum)
        ]
        counts.append([[k, shots - k] for k in draws])
        contrasts.append((-1) ** (i - center) * 2 * (draws[0] - draws[1]) / shots)
    # Each contrast is twice a difference of two binary proportions. Intersect
    # the cosine interval with its physical range even for a weak middle read.
    delta = 4 * mode_waves.RADIUS
    assert abs(contrasts[1]) > delta
    ratios = [
        (a + c) / (2 * b)
        for a, b, c in product(*[(v - delta, v + delta) for v in contrasts])
    ]
    wave = [acos(min(1, max(ratios))), acos(max(-1, min(ratios)))]
    period = condition["physical_bench_full_elapsed_period"]
    a, b, ga, gb = cycle.layers(
        n, condition["physical_source_link_duration"] / schedule.DELTA, 1
    )
    rotation = b @ a
    np.testing.assert_allclose(rotation, guide.r, atol=2e-14, rtol=0)
    tangent = gb @ rotation + b @ ga @ a
    # The short guarded calendar cancels its calibrated private and end phases.
    # The ordinary one-mode minus vacuum energy integrates the two active contacts.
    derivative = 1j * rotation.T @ tangent
    j, h = experiment.couplings(8)
    left, crossing = np.arange(0, 2 * n, 2), np.arange(1, 2 * n - 1, 2)
    energies = []
    for v in guide.modes[:, :2].T:
        change = 2 * np.imag(np.outer(v, v.conj()))
        after = a @ change @ a.T
        integral = -h * schedule.DELTA * sum(change[left, left + 1]) + j * condition[
            "physical_source_link_duration"
        ] * sum(after[crossing, crossing + 1])
        energies.append(float(integral / period))
        np.testing.assert_allclose(
            integral, (np.vdot(v, derivative @ v) / 2).real, atol=2e-13, rtol=0
        )
    standard = condition["finite_guide_records"][str(n)]["ordinary_energy"]
    assert abs(energies[0] - standard["ordinary_one_mode_minus_vacuum"]) < 2e-12
    assert energies[1] > standard["ordinary_light_cutoff"]
    forecast = mode_waves.forecast(
        wave, condition["calibrated_two_layer_angles"], period
    )
    expected = forecast["no_fit_clock_frequency_interval"]
    phase = float(-np.angle(np.vdot(vector, guide.r @ vector)))
    clock = experiment.phase_reader(phase, rng, schedule.CYCLES)
    measured = [
        (clock["energy"] + s * clock["simultaneous_error"]) / period for s in (-1, 1)
    ]
    assert max(measured[0], expected[0]) <= min(measured[1], expected[1])
    full_duty = mode_waves.forecast(wave, full_angles, period)[
        "no_fit_clock_frequency_interval"
    ]
    if duty != "1":
        assert full_duty[1] < measured[0]
    return {
        "wave_number_interval": wave,
        "three_spatial_count_pairs_occupied_then_vacuum": counts,
        "clock_frequency_interval": measured,
        "clock_counts_xy": clock["counts_xy"],
        "period": period,
        "angles": condition["calibrated_two_layer_angles"],
        "frequency_from_spatial_record": expected,
        "frequency_if_full_duty_relation_used": full_duty,
        "ordinary_energies_above_vacuum_first_two": energies,
        "ordinary_energy_cutoff": standard["ordinary_light_cutoff"],
    }


def measure():
    tape = json.loads(gzip.decompress(TAPE.read_bytes()))
    light = json.loads(LIGHT.read_bytes())
    bench = json.loads(BENCH.read_bytes())
    parent = json.loads(HERALD.read_bytes())
    allowance = parent["native_parent_meter"][
        "per_exchange_and_later_event_probability_allowance"
    ]
    assert sha256(BENCH.read_bytes()).hexdigest() == parent["input_sha256"]
    assert read.SHOTS == tape["simulated_launches_per_original_bank"]
    assert tape["raw_axes"] == [
        "parent_word",
        "charge",
        "clock_bin_and_vacuum_or_outside",
    ]
    assert (
        tape["raw_clock_order"]
        == "vacuum then nonvacuum for each positive diagonal bin, outside last"
    )
    assert tape["raw_charges"] == [-2, 0, 2]
    assert tape["raw_parent_words"] == {
        "parent_only": [1, -1],
        "omitted_parent": [None],
    }
    rng = np.random.default_rng(SEED)
    full = bench["panels"]["1"]
    emission, waves = {}, {}
    for n, raw in tape["panels"].items():
        rails = [
            r
            for pair in raw["audited_native_product_stock_setup"]
            for r in pair["physical_dimer"]
        ]
        source = full["finite_guide_records"][n]
        assert rails == source["physical_guide_rails"]
        words = source["physical_terminal_vacuum_analyzer"][
            "planted_mode_and_vacuum_exchange_words"
        ]
        for index in (0, 1):
            flipped = [
                j
                for j, (a, b) in enumerate(
                    zip(words["[]"], words[str([index])], strict=True)
                )
                if a != b
            ]
            assert flipped == [index]
        emission[n] = measure_emission(raw, light["lengths"][n], allowance)
        for mode in ("mode_1", "mode_2"):
            lower = [
                r[mode]["parent_only"]["excess_lower_per_original_launch"]
                for r in emission[n]["cases"]
            ]
            resolved = sum(x > 0 for x in lower)
            assert resolved == (0 if n == "23" and mode == "mode_2" else 8)
            emission[n][mode + "_summary"] = {
                "positive_comparisons": resolved,
                "lower_range": [min(lower), max(lower)],
            }
        if n == "45":
            for case in emission[n]["cases"]:
                edge = case["edge_without_second_mode"]
                assert (
                    edge["hot_probability_interval"][0]
                    > edge["upper_if_second_mode_absent"]
                )
    # Both target reductions reuse the same parent marginal and four joint
    # bin counts in each arm/read bank. No new sampling assumption is needed.
    count_intervals = sum(
        len(row["cases"]) * len(read.ARMS) * 2 * (1 + len(row["four_labels"]))
        for row in emission.values()
    )
    family_limit = tape["simultaneous_count_interval_family_limit"]
    assert count_intervals <= family_limit and 2 * read.TAIL * family_limit <= 0.01
    for duty, condition in bench["panels"].items():
        waves[duty] = {
            n: second_mode_wave(
                int(n), duty, condition, full["calibrated_two_layer_angles"], rng
            )
            for n in emission
        }
    return {
        "input_sha256": {
            str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest()
            for p in (TAPE, HERALD, LIGHT, BENCH)
        },
        "all_original_launches_per_arm": read.SHOTS,
        "common_count_confidence": light["simultaneous_count_confidence"],
        "distinct_parent_and_joint_count_intervals": count_intervals,
        "herald_probability_allowance_per_sign": allowance,
        "emission": emission,
        "multiplicity_control": compare_multiplicities(tape["panels"]["45"]),
        "second_mode_space_and_time": waves,
        "wave_seed": SEED,
        "starts_per_spatial_bank": mode_waves.SHOTS,
        "starts_per_temporal_quadrature": experiment.SHOTS,
        "clock_dwell_periods": schedule.CYCLES.tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = measure()
    receipt = HERE / "results.json"
    if args.write:
        receipt.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        verify.compare(json.loads(receipt.read_bytes()), result)
    for n, row in result["emission"].items():
        print(n, "dimers, second-mode excess:", row["mode_2_summary"])


if __name__ == "__main__":
    main()
