"""Internal finite Row 9 development with a scale- and origin-checked full-band clock."""

import argparse
import gzip
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

import clock as clock_model


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "confirmation"))
import run as confirmation


LENGTHS = (21, 23, 45, 47)
HOLDS = (4, 8)
ORIGINS = (0.0, 0.5)
PARENT_SEED = 739045
RECORD_SEED = 219711
NAMED_PROBE = "8/31:8:X"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def branches(source, stock, periods, native):
    """Parent and far taps act on the same launch with omissions retained."""
    outcomes = {}
    for name, (kind, cut) in native.ARM.items():
        initial, prediction, parity = native.source_law(
            source.guide,
            source.bath,
            source.prepared_bath,
            stock,
            kind,
            cut,
            periods,
            source.pulse["packet_site"],
        )
        split = {}
        for read, (p_signs, f_signs) in native.READS.items():
            tape = []
            for p in p_signs:
                result = []
                p_mass, parent = native.far.read_exchange(prediction, 0, p)
                for f in f_signs:
                    if parent is None:
                        result.append((0.0, None))
                    else:
                        f_mass, target = native.far.read_exchange(parent, source.n - 1, f)
                        result.append((p_mass * f_mass, target))
                tape.append(result)
            split[read] = tape
        outcomes[name] = {
            "parity": parity,
            "cut": cut,
            "calibrated_parent_upper_at_launch": float((1 - initial[0, 1]) / 2),
            "read_branches": split,
            "before_receiver_far_exchange_plus_per_input": float(
                (1 + prediction[-2, -1]) / 2
            ),
        }
    return outcomes


def probe_factors(native):
    support, response, errors = native.charge_references()
    assert NAMED_PROBE == "8/31:8:X"
    return {
        "signed_pointers_and_true_inventory": support,
        "measured_conditioned_ports": {
            f"{dwell}:{contrast}:{axis}": np.array(
                [s[q][axis] for q in native.CHARGES]
            )
            for (dwell, contrast), s in response.items()
            for axis in ("X", "Y")
        },
        "physical_before_after_probe_errors": errors,
    }


def prepare_bank(clock, split, parity, probe, records, rng):
    tape = np.asarray(
        [[clock.inspect(c, w, parity) for w, c in line] for line in split]
    )
    # The signed probe is a scalar on each stored charge branch. Right
    # multiplication by P(probe exit | charge) retains the full common event.
    joint = tape[..., None] * probe[None, None, :, None, :]
    record = records.draw(joint, rng)
    records.validate_bank(record, joint.shape)
    return record


def windows(source, enclosure, native, clock_size=None):
    cutoff = enclosure["lower_and_upper_parent_cutoff_phase"][0]
    if clock_size is None:
        rule = clock_model.plan(enclosure)
        clock_size = rule["labels"]
        sizes = sorted({clock_model.BASE, max(clock_model.BASE, clock_size // 2), clock_size})
    else:
        rule, sizes = None, [clock_size]
    return rule, {
        f"{labels}:{origin:g}": {
            width: clock_model.WideClock(source, width, labels, origin, cutoff, native)
            for width in (2, 3)
        }
        for labels in sizes
        for origin in ORIGINS
    }


def point_pad(source, wide, enclosure):
    k = enclosure["light_count"]
    return {
        "positive_calibrated_phase_lines_below_threshold": enclosure[
            "independent_phase_centers"
        ][:k].tolist(),
        "certified_off_light_one_mode_annihilator_bound": float(np.linalg.norm(wide.ann[:, k:])),
        "zero_charge_opening_amplitude_allowance": 1 - source.cfg.survival,
    }


def estimate(record, index, aperture, physical, native, records):
    model_and_counts = records.probability_range(record, (*index, 1, slice(None, -1, 2), 0))
    mass = records.probability_range(record, (*index, slice(None), slice(None), slice(None)))
    result = {}
    for name, p, w in zip(("computed", "simulated"), model_and_counts, mass, strict=True):
        interval = native.no_light_bound(p, w, aperture, physical)
        result[name] = {
            "actual_event_interval": p,
            "preopening_light_contribution_interval": interval
            if aperture["positive_calibrated_phase_lines_below_threshold"] else [0.0, 0.0],
        }
    return result


def source_excess(data, stat):
    field = "preopening_light_contribution_interval"
    return data["excited_parent"][stat][field][0] - max(
        data[key][stat][field][1] for key in ("cold_parent", "cut_restored_at_detector")
    )


def underlying_lone_mode(branch, source, light_count, parity, native):
    weight, covariance = branch
    if covariance is None or parity == 1:
        return 0.0
    coeff = clock_model.odd_component(covariance, source.guide, native)
    return weight * float(np.vdot(coeff[:light_count], coeff[:light_count]).real)


def all_origins(source, arms, width, stock, periods, domain, enclosure, native):
    """Use the complete modal word audit only for the universal implication."""
    pulses = native.Receiver(source, width, native.antecedent_phase(source.n),
                             enclosure["lower_and_upper_parent_cutoff_phase"][0], None)
    comparisons = {}
    clock_pad = domain["full_controlled_clock_operator_allowance"]
    for name, row in arms.items():
        branch = row["read_branches"]["parent_only"][0][0]
        prior = underlying_lone_mode(branch, source, enclosure["light_count"], row["parity"], native)
        allowance = pulses.allowance(row["cut"], periods, stock) + clock_pad
        off = domain["all_offsets_off_band_amplitude_bound"]
        opening = 1 - source.cfg.survival
        nuisance = sqrt(branch[0]) * (off + opening) + allowance
        lower = prior**0.5 * domain["all_offsets_light_amplitude_lower"]
        upper = prior**0.5 * domain["all_offsets_light_amplitude_upper"]
        comparisons[name] = {
            "lower_parent_branch_probability": branch[0],
            "joint_low_single_mode_word_from_compiled_analyzer": prior,
            "contamination_and_physical_amplitude_allowance": nuisance,
            "actual_full_band_event_lower_and_upper_at_all_clock_origins": [
                max(0.0, lower - nuisance)**2, min(1.0, (upper + nuisance)**2)
            ],
        }
    field = "actual_full_band_event_lower_and_upper_at_all_clock_origins"
    return {
        "arms": comparisons,
        "minimum_actual_source_excess_within_certified_family": comparisons["excited_parent"][field][0]
        - max(comparisons[key][field][1] for key in ("cold_parent", "cut_restored_at_detector")),
        "nominal_pointwise_excess_predicate_invariant_under_common_origin": (
            comparisons["excited_parent"]["joint_low_single_mode_word_from_compiled_analyzer"]
            > max(comparisons[key]["joint_low_single_mode_word_from_compiled_analyzer"]
                  for key in ("cold_parent", "cut_restored_at_detector"))
        ),
    }


def acquire(source, stock, hold, arms, receivers, enclosure, probe, native, records, rng):
    entries = {}
    for settings, mouths in receivers.items():
        panel = {}
        for width, wide in mouths.items():
            pulses = native.Receiver(
                source, width, native.antecedent_phase(source.n),
                enclosure["lower_and_upper_parent_cutoff_phase"][0], None,
            )
            aperture = point_pad(source, wide, enclosure)
            full_banks, checks = {}, {key: {} for key in native.READS}
            signed = []
            for arm, launch in arms.items():
                cycle_uncertainty = clock_model.clock_error(source.n, wide.labels)
                physical = pulses.allowance(launch["cut"], source.n * hold, stock) + cycle_uncertainty
                full_banks[arm] = {
                    "calibrated_parent_upper_at_launch": launch["calibrated_parent_upper_at_launch"],
                    "before_receiver_far_exchange_plus_per_input": launch[
                        "before_receiver_far_exchange_plus_per_input"
                    ],
                    "parity_at_launch_and_aperture": launch["parity"],
                    "total_physical_amplitude_allowance": physical,
                    "record_by_read": {},
                }
                subset = full_banks[arm]["record_by_read"]
                for read, split in launch["read_branches"].items():
                    subset[read] = prepare_bank(wide, split, launch["parity"], probe, records, rng)
                    indices = ["parent_plus", "far_minus"] if read == "both" else ["main"]
                    checks[read][arm] = {
                        label: estimate(subset[read], (0, 1) if label == "far_minus" else (0, 0),
                                        aperture, physical, native, records)
                        for label in indices
                    }
                if arm == "excited_parent":
                    whole = subset["parent_only"]
                    for i, q in enumerate(native.CHARGES):
                        model, counts = records.probability_range(
                            whole, (slice(None), 0, i, slice(None), slice(None))
                        )
                        signed.append({
                            "charge_value": q,
                            "nominal_interval": model,
                            "physical_probability_lower": max(0, sqrt(model[0]) - physical)**2,
                            "synthetic_interval": counts,
                        })
            aggregate = {
                read: {
                    side: {
                        name: source_excess({arm: pick[side] for arm, pick in entries.items()}, name)
                        for name in ("computed", "simulated")
                    }
                    for side in next(iter(entries.values()))
                }
                for read, entries in checks.items()
            }
            panel[str(width)] = {
                "selected_full_diagonal_labels": wide.bins,
                "aperture_and_spectrum": aperture,
                "native_opening_validation": wide.phase_validation_error,
                "independent_same_clock_signed_references": wide.signed_checks,
                "independent_rank_one_replay_max_error": wide.vacuum_oracle_error,
                "joint_aperture_charge_rates_on_hot_arm": signed,
                "all_joint_intervals": checks,
                "lower_source_excesses": aggregate,
                "raw_records_by_arm": full_banks,
            }
        entries[settings] = panel
    return entries


def development(native, records, sensitivity):
    parent_rng, draws = (
        np.random.default_rng(seed) for seed in (PARENT_SEED, RECORD_SEED)
    )
    ordinary = clock_model.native_ordinary_oracle(native)
    probe = probe_factors(native)
    axes = probe["measured_conditioned_ports"]
    assert all(np.array_equal(axes[key][1], (1, 0)) for key in ("8/31:8:X", "16/31:8:X"))
    assert all(abs(axes[key][0, 0] - axes[key][2, 0]) > 0.1 for key in ("8/31:8:Y", "16/31:8:Y"))
    panels = {}
    for n in LENGTHS:
        panel = panels[str(n)] = {}
        try:
            geom = native.geometry(n)
        except (AssertionError, ValueError) as error:
            panel["geometry_refusal"] = str(error) or "Native matched degree/address rule refused"
            continue
        if set(geom[-2]) != {2, 3}:
            panel["geometry_refusals"] = geom[-1]
            continue
        matched_size = None
        for duty in (1.0, 0.5):
            reading = panel[format(duty, "g")] = {}
            source = native.ShortSource(n, duty, geom)
            parent = records.clock_phase(source, parent_rng)
            try:
                enclosure = clock_model.spectrum(source, parent, native)
                resolution, receivers = windows(source, enclosure, native, matched_size)
            except ValueError as failure:
                reading["independent_enclosure_refusal"] = str(failure)
                continue
            if matched_size is None:
                matched_size = resolution["labels"]
            reading.update({
                "parent_calibration": parent,
                "spectrum_from_independent_pulses": enclosure,
                "matched_clock_resolution": matched_size,
                "calibrated_resolution_rule": resolution,
                "ground_and_analyzer": source.analyzer,
                "bath": source.preparation,
                "duration_in_exchange_units": source.cfg.period,
                "holds": {},
                "independently_prepared_native_product_stock": sensitivity.product_preparation(source),
            })
            standard = records.source_standards(source, next(iter(receivers.values()))[2].source.mount(
                2, native.antecedent_phase(n), enclosure["lower_and_upper_parent_cutoff_phase"][0]
            ), parent_rng)
            reading["motion_liveness_and_independent_injections"] = standard
            uniform = clock_model.uniform_band(enclosure, source.guide, matched_size) if resolution else None
            reading["all_origins_at_resolved_clock"] = uniform
            for hold in HOLDS:
                stocks = reading["holds"][str(hold)] = {}
                for stock in sensitivity.STOCKS:
                    arms = branches(source, stock, n * hold, native)
                    stocks[stock] = {
                        "clock_banks": acquire(source, stock, hold, arms, receivers, enclosure,
                                               axes[NAMED_PROBE], native, records, draws),
                        "all_origins": {
                            str(width): all_origins(source, arms, width, stock, n * hold, uniform, enclosure, native)
                            for width in (2, 3)
                        } if uniform is not None else None,
                    }
    return {
        "scope": "Local development only, exposed and neighboring layouts. Source outcome laws with labeled synthetic draws.",
        "parent_and_event_seeds": [PARENT_SEED, RECORD_SEED],
        "count_budget_per_original_bank": records.SHOTS,
        "sampling_grid": records.GRID,
        "named_probe_output": NAMED_PROBE,
        "active_charge_axes": probe,
        "independent_full_native_energy_oracle": ordinary,
        "record_axes": ["parent", "far_exchange", "aperture_charge", "Fourier_bin_with_vacuum_bit_or_outside", "probe_port"],
        "clock_bin_order": "vacuum/nonvacuum pairs by labelled diagonal phase, followed by the complete outside",
        "parent_and_far_axis_words": native.READS,
        "charge_axis_words": native.CHARGES,
        "panels": panels,
    }


def json_default(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    return value.item()


def print_summary(result):
    for length, panel in result["panels"].items():
        if "1" not in panel:
            print(length, panel)
            continue
        for duty, reading in panel.items():
            if "holds" not in reading:
                print(length, duty, reading)
                continue
            print(length, duty, reading["matched_clock_resolution"],
                  reading["spectrum_from_independent_pulses"]["light_count"], flush=True)
            for hold, stocks in reading["holds"].items():
                for stock, cell in stocks.items():
                    values = [a["lower_source_excesses"]["parent_only"]["main"]["computed"]
                              for label, mouths in cell["clock_banks"].items()
                              if label.startswith(str(reading["matched_clock_resolution"]) + ":")
                              for a in mouths.values()]
                    domain = cell["all_origins"]
                    uniform = min(row["minimum_actual_source_excess_within_certified_family"]
                                  for row in domain.values()) if domain else None
                    print(length, duty, hold, stock, min(values), uniform, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rer", type=Path, default=confirmation.default_checkout())
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.output is not None and args.output.exists():
        parser.error("The evidence destination already exists")
    rer = args.rer.resolve()
    sys.path.insert(0, str(rer))
    import instrument as native
    import records
    import sensitivity

    bound = HERE.parent / "confirmation" / "bindings.json"
    assert confirmation.code_bindings(rer) == json.loads(bound.read_bytes())
    result = development(native, records, sensitivity)
    result["source_digests"] = {
        "source_and_inherited_receivers": digest(bound),
        "clock.py": digest(HERE / "clock.py"),
        "run.py": digest(HERE / "run.py"),
        "design": digest(HERE / "DESIGN.md"),
    }
    if args.output:
        encoded = (json.dumps(result, default=json_default, allow_nan=False,
                              separators=(",", ":")) + "\n").encode()
        with args.output.open("xb") as out:
            out.write(gzip.compress(encoded, compresslevel=6, mtime=0))
    print_summary(result)


if __name__ == "__main__":
    main()
