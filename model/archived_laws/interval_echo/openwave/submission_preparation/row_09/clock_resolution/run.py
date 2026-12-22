"""Replay three spectral margins from one complete exposed Row 9 clock tape."""

import argparse
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binom


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "confirmation"))
import run as confirmation


MARGINS = (0, 1, 2)
READS = {"parent_only": (1, -1), "omitted_parent": (None,)}
SEED = 41609023
POWER_BUDGETS = tuple(2**j for j in range(32, 45, 2))
POWER_CONTRAST_TAIL = 0.01 / 6
COMPARISON_ARMS = (
    "excited_parent",
    "cold_parent",
    "cut_restored_at_detector",
)


def full_bank(state, parities, receivers, signs, instrument, records, rng):
    """Disjoint diagonal labels keep both terminal vacuum outcomes and outside."""
    rows = []
    for sign in signs:
        weight, projected = instrument.far.read_exchange(state, 0, sign)
        laws = np.asarray([r.observe(projected, weight, parities) for r in receivers])
        charge_totals = laws.sum(axis=2)
        for totals in charge_totals:
            np.testing.assert_allclose(totals, charge_totals[0], atol=4e-12, rtol=0)
        positives = laws[:, :, :2].transpose(1, 0, 2).reshape(3, -1)
        bank = np.column_stack((positives, charge_totals[0] - positives.sum(axis=1)))
        np.testing.assert_allclose(bank.sum(), weight, atol=4e-12, rtol=0)
        rows.append(bank)
    bank = records.draw(rows, rng)
    records.validate_bank(bank, (len(signs), 3, 2 * len(receivers) + 1))
    return bank


def selection(indices, receivers):
    members = [receivers[i] for i in indices]
    return {
        "labels_by_bin": [r.label for r in members],
        "positive_calibrated_phase_lines_below_threshold": members[0].q_phases,
        "certified_off_light_one_mode_annihilator_bound": sqrt(
            sum(r.bright**2 for r in members)
        ),
        "zero_charge_opening_amplitude_allowance": 1 - members[0].source.cfg.survival,
    }


def estimates(bank, indices, aperture, allowance, instrument, records):
    kept = (0, 1, 2 * np.asarray(indices))
    mass = (0, slice(None), slice(None))
    hot = records.probability_range(bank, kept)
    selected = records.probability_range(bank, mass)
    centers = np.asarray(bank["computed_probability_centers"])
    event_center = max(0.0, float(centers[kept].sum()))
    parent_center = float(centers[mass].sum())
    bounds = {
        statistic: instrument.no_light_bound(p, tot, aperture, allowance)
        for statistic, p, tot in zip(("computed", "simulated"), hot, selected, strict=True)
    }
    bounds["computed_before_sampling_grid_allowance"] = instrument.no_light_bound(
        [event_center, event_center], [parent_center, parent_center], aperture, allowance
    )
    return {
        "counts_accepted": int(np.asarray(bank["counts_from_algebraic_law"])[kept].sum()),
        "counts_in_parent_branch": int(
            np.asarray(bank["counts_from_algebraic_law"])[mass].sum()
        ),
        "joint_probability_interval": dict(zip(("computed", "simulated"), hot)),
        "single_light_probability_interval": bounds,
        "physical_hilbert_amplitude_allowance": allowance,
    }


def excess(estimations, statistic):
    return estimations["excited_parent"]["single_light_probability_interval"][
        statistic
    ][0] - max(
        estimations[arm]["single_light_probability_interval"][statistic][1]
        for arm in COMPARISON_ARMS[1:]
    )


def count_envelope(total, p, lower):
    # Quantiles at half the allocated tail give numerical room. The final
    # inequality is checked independently on the CDF or survival tail.
    if lower:
        k = int(binom.ppf(POWER_CONTRAST_TAIL / 2, total, p))
        assert binom.cdf(k - 1, total, p) <= POWER_CONTRAST_TAIL
    else:
        k = int(binom.isf(POWER_CONTRAST_TAIL / 2, total, p))
        assert binom.sf(k, total, p) <= POWER_CONTRAST_TAIL
    return k


def power_curve(tapes, indices, aperture, instrument, records):
    """Conservative repeated-draw guarantee for this one computed-law contrast."""
    cases = {}
    for name in COMPARISON_ARMS:
        record = tapes[name]
        tape = record["count_banks"]["parent_only"]
        shape = np.asarray(tape["computed_probability_centers"]).shape
        grid, numerical = records.sampling_grid(tape["computed_probability_centers"])
        grid = grid.reshape(shape)
        joint = float(grid[0, 1, 2 * np.asarray(indices)].sum())
        mass = float(grid[0].sum())
        cases[name] = joint, mass, numerical, record["amplitude_allowance"]
    curves = []
    for total in POWER_BUDGETS:
        intervals = {}
        for name, (p, w, numerical, allowance) in cases.items():
            hot = name == "excited_parent"
            k = count_envelope(total, p, hot)
            m = count_envelope(total, w, False)
            lo, hi = records.clopper_pearson(k, total)
            upper_weight = records.clopper_pearson(m, total)[1]
            interval = instrument.no_light_bound(
                [max(0.0, lo - numerical), min(1.0, hi + numerical)],
                [0.0, min(1.0, upper_weight + numerical)],
                aperture,
                allowance,
            )
            intervals[name] = {"single_light_probability_interval": {"guarantee": interval}}
        guaranteed = excess(intervals, "guarantee")
        curves.append(
            {
                "launches_per_bank": total,
                "lower_source_excess_with_at_least_99_percent_repeat_probability": guaranteed,
                "guarantees_positive_contrast": guaranteed > 0,
            }
        )
    return curves


def acquisition(instrument, records, sensitivity, expected):
    rng = np.random.default_rng(SEED)
    panels = {}
    spacing = 2 * pi / instrument.PHASE_REFERENCE_LABELS
    max_archive_difference = 0.0
    for n in (23, 45):
        source = instrument.ShortSource(n, 1, instrument.geometry(n))
        calibration = records.clock_phase(source, rng)
        cutoff = 0.1 * calibration["parent_phase_interval"][0]
        bins = [j for j in range(1, int(cutoff / spacing) + 1) if j * spacing < cutoff]
        chosen = {
            m: [i for i, j in enumerate(bins) if (j + m) * spacing < cutoff]
            for m in MARGINS
        }
        assert all(chosen.values())
        assert [
            [i for i, j in enumerate(bins) if (j + m) * spacing < 0.1 * source.parent_phase]
            for m in MARGINS
        ] == list(chosen.values())
        product_setup = sensitivity.product_preparation(source)
        case = panels[str(n)] = {
            "parent_clock": calibration,
            "phase_cutoff": cutoff,
            "full_positive_diagonal_bins": bins,
            "audited_native_product_stock_setup": product_setup,
            "apertures": {},
        }
        for width in (2, 3):
            receivers = [source.mount(width, j * spacing, cutoff) for j in bins]
            orders = case["apertures"][str(width)] = {
                "geometry": source.mouths[width],
                "native_aperture": receivers[0].physical,
                "holds": {},
            }
            for hold in (4, 9):
                groups = orders["holds"][str(hold)] = {}
                for stock in sensitivity.STOCKS:
                    tapes = {}
                    for name, (kind, cut) in instrument.ARM.items():
                        _, state, parities = instrument.source_law(
                            source.guide,
                            source.bath,
                            source.prepared_bath,
                            stock,
                            kind,
                            cut,
                            n * hold,
                            source.pulse["packet_site"],
                        )
                        tapes[name] = {
                            "amplitude_allowance": receivers[0].allowance(
                                cut, n * hold, stock
                            ),
                            "count_banks": {
                                label: full_bank(
                                    state,
                                    parities,
                                    receivers,
                                    signs,
                                    instrument,
                                    records,
                                    rng,
                                )
                                for label, signs in READS.items()
                            },
                        }
                    comparison = {}
                    for m, indices in chosen.items():
                        aperture = selection(indices, receivers)
                        readback = {}
                        for read in READS:
                            estimates_by_arm = {
                                name: estimates(
                                    row["count_banks"][read],
                                    indices,
                                    aperture,
                                    row["amplitude_allowance"],
                                    instrument,
                                    records,
                                )
                                for name, row in tapes.items()
                            }
                            readback[read] = {
                                "arm_estimates": estimates_by_arm,
                                "lower_source_excess": {
                                    s: excess(estimates_by_arm, s)
                                    for s in (
                                        "computed",
                                        "simulated",
                                        "computed_before_sampling_grid_allowance",
                                    )
                                },
                            }
                        if m == 0:
                            old = expected[str(n)][str(hold)][stock][str(width)][
                                "all_positive_diagonal_fourier_bins_below_parent_threshold"
                            ]["computed_lower_excesses"]
                            error = max(
                                abs(
                                    row["lower_source_excess"][
                                        "computed_before_sampling_grid_allowance"
                                    ]
                                    - old["lower_parent" if read == "parent_only" else read]
                                )
                                for read, row in readback.items()
                            )
                            max_archive_difference = max(max_archive_difference, error)
                        comparison[str(m)] = {
                            "eligible_bins": [bins[i] for i in indices],
                            "aperture_allowances": aperture,
                            "readback": readback,
                            "repeat_count_design": power_curve(
                                tapes, indices, aperture, instrument, records
                            ),
                        }
                    groups[stock] = {
                        "common_tape_per_arm": tapes,
                        "replays_by_resolution_margin_in_bins": comparison,
                    }
    assert max_archive_difference < 5e-11, max_archive_difference
    return {
        "scope": "Retrospective only. Exposed 23/45 dimer lengths at 4n/9n. "
        "The one-bin comparison was chosen after the zero-margin failure.",
        "phase_grid_spacing": spacing,
        "simulated_launches_per_original_bank": records.SHOTS,
        "clock_and_event_stream_seed": SEED,
        "probability_sampling_grid_denominator": records.GRID,
        "simultaneous_count_interval_family_limit": records.FAMILY_LIMIT,
        "per_contrast_repeat_guarantee": 1 - 6 * POWER_CONTRAST_TAIL,
        "raw_axes": ["parent_word", "charge", "clock_bin_and_vacuum_or_outside"],
        "raw_parent_words": READS,
        "raw_charges": instrument.CHARGES,
        "raw_clock_order": "vacuum then nonvacuum for each positive diagonal bin, outside last",
        "stock_names": sensitivity.STOCKS,
        "preexisting_all_bin_computed_excess_max_replay_difference": max_archive_difference,
        "panels": panels,
    }


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rer", type=Path, default=confirmation.default_checkout())
    parser.add_argument("--output", type=Path)
    options = parser.parse_args()
    rer = options.rer.resolve()
    sys.path.insert(0, str(rer))
    import instrument
    import records
    import sensitivity

    binding_file = HERE.parent / "confirmation" / "bindings.json"
    archive = HERE.parent / "confirmation" / "development.json"
    binding = json.loads(binding_file.read_bytes())
    assert confirmation.code_bindings(rer) == binding
    exposed = json.loads(archive.read_bytes())["sensitivity"]
    result = acquisition(instrument, records, sensitivity, exposed)
    result["source_sha256"] = {
        "clock_resolution_runner": digest(Path(__file__).resolve()),
        "confirmation_bindings": digest(binding_file),
        "confirmation_development": digest(archive),
    }
    if options.output:
        with options.output.open("x") as out:
            out.write(confirmation.encode(result) + "\n")
    for n, panels in result["panels"].items():
        for width, aperture in panels["apertures"].items():
            for hold, stocks in aperture["holds"].items():
                for name, stock in stocks.items():
                    print(n, width, hold, name)
                    for m, window in stock["replays_by_resolution_margin_in_bins"].items():
                        row = window["readback"]["parent_only"]["lower_source_excess"]
                        sufficient = next(
                            (
                                v["launches_per_bank"]
                                for v in window["repeat_count_design"]
                                if v["guarantees_positive_contrast"]
                            ),
                            None,
                        )
                        print(
                            f"  {m} bins margin, kept {len(window['eligible_bins'])}: "
                            f"{row['computed']:+.8g} exact, {row['simulated']:+.8g} counts, "
                            f"{sufficient} launches guarantee repeat contrast"
                        )


if __name__ == "__main__":
    main()
