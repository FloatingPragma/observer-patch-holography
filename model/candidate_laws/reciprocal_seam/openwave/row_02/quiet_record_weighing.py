"""Weigh conditional quiet records using only archived local detector probabilities."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "compact-lepton-tag.json"
MOUTHS = 123
SLOTS = 9 * MOUTHS
TRIALS_PER_LABEL = 1 << 17
REFERENCE_TRIALS = 1 << 23
BATCH = 8192
ALPHA = 0.05 / 200  # simultaneous bound for all 148 binomial proportions or fewer
RATES = (8, 16)
SEED = 95022026


def bounds(n, total):
    return [
        float(beta.ppf(ALPHA / 2, n, total - n + 1)) if n else 0.0,
        float(beta.isf(ALPHA / 2, n + 1, total - n)) if n < total else 1.0,
    ]


def quiet_record(panel):
    # Sparse omitted edges have zero response in this instrument's finite support.
    odds = np.zeros((MOUTHS, 9))
    rows = panel["edge_counts"]
    assert len(rows) <= MOUTHS and len({(a, b) for a, b, *_ in rows}) == len(rows)
    for i, (_, _, odd, sharp) in enumerate(rows):
        odds[i, 0] = odd / panel["edge_shots"]
        odds[i, 1:] = sharp / panel["edge_shots"]
    return odds.ravel()


def calibrate(rate, rng, fixed):
    # One certain click slot out of 1107. Count hits without generating millions of empty slots.
    survivors = 0
    for start in range(0, REFERENCE_TRIALS, 65536):
        n = min(65536, REFERENCE_TRIALS - start)
        draws = rate if fixed else rng.poisson(rate, n)
        hits = rng.binomial(draws, 1 / SLOTS, size=n)
        survivors += np.count_nonzero(hits == 0)
    lower, upper = bounds(survivors, REFERENCE_TRIALS)
    return {
        "quiet": int(survivors),
        "issued": REFERENCE_TRIALS,
        "beta": float(-np.log(survivors / REFERENCE_TRIALS)),
        "beta_interval": [-np.log(upper), -np.log(lower)],
    }


def trial(lookup, rate, issued, rng, fixed):
    quiet = 0
    bookings = 0
    clicked = 0
    for start in range(0, issued, BATCH):
        n = min(BATCH, issued - start)
        counts = np.full(n, rate) if fixed else rng.poisson(rate, n)
        groups = np.repeat(np.arange(n), counts)
        slots = rng.integers(SLOTS, size=len(groups))
        detected = rng.random(len(groups)) < lookup[slots]
        quiet += n - len(np.unique(groups[detected]))
        clicked += int(np.count_nonzero(detected))
        bookings += len(groups)
    return {
        "quiet": int(quiet),
        "issued": int(issued),
        "replica_tests": bookings,
        "clicks": clicked,
    }


def relative_energy(obs, vacuum, reference):
    q = obs["quiet"] / obs["issued"]
    q0 = vacuum["quiet"] / vacuum["issued"]
    delta = -np.log(q / q0)
    if obs is vacuum:
        return 0.0, [0.0, 0.0]
    ql, qu = bounds(obs["quiet"], obs["issued"])
    vl, vu = bounds(vacuum["quiet"], vacuum["issued"])
    bl, bu = reference["beta_interval"]
    ends = [-np.log(qu / vl), -np.log(ql / vu)]
    possible = [x / y for x in ends for y in (bl, bu)]
    return float(delta / reference["beta"]), [min(possible), max(possible)]


def phase_read(raw):
    n = raw["issued_per_axis"]
    x = raw["x_bright"]
    y = raw["y_bright"]
    z = (2 * x / n - 1) + 1j * (2 * y / n - 1)
    center = np.angle(z)
    xs = 2 * np.array(bounds(x, n)) - 1
    ys = 2 * np.array(bounds(y, n)) - 1
    corners = [
        center + np.angle((u + 1j * v) * np.exp(-1j * center)) for u in xs for v in ys
    ]
    return -center / raw["time"], [
        -max(corners) / raw["time"],
        -min(corners) / raw["time"],
    ]


def phase_checks(rows):
    out = {}
    for name, panel in rows.items():
        measurements = []
        pairs = zip(
            panel["controlled_clock_on_matched_tag_and_exposure"],
            rows["empty"]["controlled_clock_on_matched_tag_and_exposure"],
        )
        for target, vacuum in pairs:
            value, (tl, tu) = phase_read(target)
            ref, (vl, vu) = phase_read(vacuum)
            measurements.append(
                {
                    "time": target["time"],
                    "frequency_minus_reference": value - ref,
                    "interval": [tl - vu, tu - vl] if name != "empty" else [0.0, 0.0],
                }
            )
        out[name] = measurements
    return out


def run(path):
    raw = path.read_bytes()
    data = json.loads(raw)
    rng = np.random.default_rng(SEED)
    panels = {
        "vacant_collar": data["empty_background_energy_by_target"],
        "filled_upper_collar": data["equal_upper_background_energy_by_target"],
    }
    records = []
    for fixed in (False, True):
        for rate in RATES:
            ref = calibrate(rate, rng, fixed)
            results = {}
            for collar, rows in panels.items():
                # Independent tagged preparations, uniform prior allocation for the demonstration.
                issued = rng.multinomial(
                    TRIALS_PER_LABEL * len(rows), np.ones(len(rows)) / len(rows)
                )
                obs = {
                    k: trial(quiet_record(row), rate, int(n), rng, fixed)
                    for (k, row), n in zip(rows.items(), issued)
                }
                for k, value in obs.items():
                    estimate, interval = relative_energy(value, obs["empty"], ref)
                    value.update(
                        {
                            "quiet_energy": estimate,
                            "interval_given_archived_click_rates": interval,
                        }
                    )
                results[collar] = obs
            records.append(
                {
                    "schedule": "fixed" if fixed else "poisson",
                    "mean_tests": rate,
                    "one_click_reference": ref,
                    "held_out_tags": results,
                }
            )
    # Only after all veto experiments are complete may the independent phase reporter be opened.
    phases = {k: phase_checks(v) for k, v in panels.items()}
    for rec in records:
        for collar, group in rec["held_out_tags"].items():
            for name, obs in group.items():
                panel = panels[collar][name]
                source_meter = quiet_record(panel)
                # Hoeffding for the original, independently sampled edge bits. One sharp bit
                # is reused in eight meter slots, so its squared error coefficient is 64.
                source_radius = np.sqrt(
                    65
                    * len(panel["edge_counts"])
                    * np.log(2 / ALPHA)
                    / (2 * panel["edge_shots"])
                )
                low, high = obs["interval_given_archived_click_rates"]
                obs["archived_meter_sum_uncertainty"] = float(source_radius)
                obs["predicted_quiet_from_archived_clicks"] = float(
                    np.exp(-rec["mean_tests"] * source_meter.mean())
                    if rec["schedule"] == "poisson"
                    else (1 - source_meter.mean()) ** rec["mean_tests"]
                )
                obs["phase_intervals_overlap"] = [
                    bool(low <= r["interval"][1] and high >= r["interval"][0])
                    for r in phases[collar][name]
                ]
                if rec["schedule"] == "poisson":
                    assert all(obs["phase_intervals_overlap"])
                    obs["interval_including_original_meter_uncertainty"] = [
                        low - source_radius,
                        high + source_radius,
                    ]
    return {
        "source_sha256": sha256(raw).hexdigest(),
        "births": data["observed_birth_arms"],
        "native_joint_admission": data["two_birth_admission"],
        "chamber_cells": data["actual_chamber_cells"],
        "edges": MOUTHS,
        "odd_slots_per_edge": 1,
        "contrast_slots_per_edge": 8,
        "seed": SEED,
        "per_binomial_alpha": ALPHA,
        "runs": records,
        "held_out_phase_gaps": phases,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "quiet-record-weighing.json")
    args = parser.parse_args()
    args.out.write_text(json.dumps(run(SOURCE), indent=2) + "\n")
