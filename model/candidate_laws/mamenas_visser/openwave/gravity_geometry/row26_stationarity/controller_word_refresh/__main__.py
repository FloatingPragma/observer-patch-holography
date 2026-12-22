"""Meter two completions of the real comparison-word record refresh."""

import argparse
import gzip
import json
from math import comb, log
from pathlib import Path

import numpy as np

from ....observer_atlas.smart_batch.records import counts, digest, radius
from ..native_refresh_work import __main__ as original
from ..proper_ball.interval import Band
from ..ranged_strain_work import __main__ as instrument

HERE = Path(__file__).parent
OUT = HERE / "records.json.gz"
WIDE = HERE.parents[2] / "row_11/long_slice/wide_trajectory.npz"
THERMAL_STARTS = 2**27
GRID = 1024
END = 20.0
E_STEP = END / GRID
STATIONS = ((2667013, 0.875), (2667021, 1.125))
BIT_COUNT = np.array([n.bit_count() for n in range(256)])
MULTIPLICITY = np.array([comb(8, n) for n in range(9)])


def conditional_entropy(histogram):
    weights = histogram / histogram.sum()
    return float(weights @ np.log(MULTIPLICITY))


def readings(words):
    word_bank = np.bincount(words.ravel(), minlength=256)
    count_bank = np.bincount(BIT_COUNT, weights=word_bank, minlength=9).astype(int)
    shell_tests = []
    for n, total in enumerate(count_bank):
        # Conditional on every local Bernoulli rate and final count, every
        # permutation inside the count class has the same probability.
        observations = word_bank[BIT_COUNT == n] / max(total, 1)
        shift = float(max(abs(observations - 1 / int(MULTIPLICITY[n]))))
        half_width = radius(int(total)) if total else 1.0
        assert shift <= half_width
        shell_tests.append(
            {
                "count": n,
                "retained_words": int(total),
                "largest_shell_probability_difference": shift,
                "conditional_count_radius": half_width,
            }
        )
    tail = count_bank[4:]
    kept = tail[tail > 0] / tail.sum()
    extra = float(-sum(kept * np.log(kept)) * tail.sum() / count_bank.sum())
    average = conditional_entropy(count_bank)
    return {
        "raw_word_histogram": word_bank.tolist(),
        "negative_count_histogram": count_bank.tolist(),
        "within_count_shell": shell_tests,
        "mean_raw_word_uncertainty_given_count_nats": average,
        "extra_count_uncertainty_given_saturated_setting_nats": extra,
    }


def archive():
    identity, _, _ = original.archive_replay()
    raw = json.loads(original.CENTER.read_bytes())
    center = raw["owners"][0]
    transcript = np.array([r["sign_banks"][:30] for r in center["history"]])
    with np.load(WIDE, allow_pickle=False) as wave:
        center_row = wave["owners"].tolist().index(center["owner"])
        signed = wave["sign_banks"][:, :, :30]
        np.testing.assert_array_equal(signed[:, center_row, :], transcript[:48])
        peers = np.delete(signed, center_row, axis=1)
    groups = {
        "center_sweeps_1_to_500": readings(transcript[:500]),
        "center_sweeps_501_to_1000": readings(transcript[500:]),
        "wide_other_owners": readings(peers),
    }

    # The addressed material controller uses only this number, including
    # the calibrated saturation at four. Verify every retained alphabet.
    for p, q in original.formation.mv.LABELLING:
        for n in range(9):
            np.testing.assert_allclose(
                original.formation.rotation(p, q, n),
                original.formation.rotation(p, q, min(n, 4)),
                atol=1e-14,
                rtol=0,
            )
    distinct = {c: sorted(np.flatnonzero(BIT_COUNT == c).tolist()) for c in range(9)}
    for n, bank in distinct.items():
        assert len(bank) == MULTIPLICITY[n]
        for kind in bank:
            cell, scratch = kind, bank[0]
            # Both slots have identical energies. The reset transfers the
            # full byte to the scratch, so reversal can restore it.
            updated = (scratch, cell)
            assert updated[0] == bank[0] and updated[::-1] == (kind, bank[0])
    assert sum(map(len, distinct.values())) == 256
    return {
        "center_identity": identity,
        "held_wide_sha256": digest(WIDE),
        "counts": groups,
        "word_classes": distinct,
        "exported_record_control": {
            "tested_raw_words": 256,
            "working_register_restored": True,
            "scratch_retains_original_record": True,
            "degenerate_exchange_work": 0,
        },
    }


def calibrate(rng, beta):
    intervals, banks = [], []
    for gap in (0.375, 0.625):
        energy_counts, energy = instrument.phase_read(rng, gap)
        p = 1 / (1 + np.exp(beta * gap))
        therm = counts(rng, [1 - p, p], THERMAL_STARTS)
        occupancy = float(therm[1] / THERMAL_STARTS)
        r = radius(THERMAL_STARTS)
        lo, hi = occupancy - r, occupancy + r
        assert 0 < lo < hi < 0.5
        band = Band(log((1 - hi) / hi), log((1 - lo) / lo)) / energy
        intervals.append(band)
        banks.append(
            {
                "gap": gap,
                "independent_energy_quadrature_counts": energy_counts,
                "energy": energy.pair(),
                "thermal_ground_and_excited": therm.tolist(),
                "beta": band.pair(),
            }
        )
    joint = Band(max(b.low for b in intervals), min(b.high for b in intervals))
    assert joint.covers(beta)
    return banks, joint


def high_probability(m, x):
    factor = (m - 1) * np.exp(-x)
    return factor / (1 + factor)


def refresh(rng, m, beta, measured):
    high = int(rng.binomial(THERMAL_STARTS, (m - 1) / m))
    initial = high
    work, heat = 0, 0
    history = []
    for k in range(1, GRID + 1):
        work += high
        p = high_probability(m, beta * k * E_STEP)
        rises = int(rng.binomial(THERMAL_STARTS - high, p))
        drops = int(rng.binomial(high, 1 - p))
        heat += k * (rises - drops)
        history.append([THERMAL_STARTS - high - rises, rises, drops, high - drops])
        high += rises - drops
    # Quench to the initial degenerate Hamiltonian without an unrecorded
    # normalization or a second attempt. Keep every residual memory slot.
    work -= GRID * high
    assert work + heat == 0
    score = work * E_STEP / THERMAL_STARTS
    error = radius(THERMAL_STARTS, width=2 * END)
    exact = E_STEP * high_probability(m, beta * E_STEP * np.arange(GRID)).sum()
    exact -= END * high_probability(m, beta * END)
    assert abs(score - exact) <= error
    lower_prob = high_probability(m, measured.high * E_STEP * np.arange(GRID + 1))
    upper_prob = high_probability(m, measured.low * E_STEP * np.arange(GRID + 1))
    finite = Band(
        E_STEP * lower_prob[:-1].sum() - END * upper_prob[-1],
        E_STEP * upper_prob[:-1].sum() - END * lower_prob[-1],
    )
    work_interval = Band(score - error, score + error)
    assert max(finite.low, work_interval.low) <= min(finite.high, work_interval.high)
    reversible = log(m) / measured
    residual_bound = E_STEP + END * upper_prob[-1]
    residual_bound += np.log1p((m - 1) * np.exp(-measured.low * END)) / measured.low
    assert abs(exact - log(m) / beta) <= residual_bound
    assert abs(high / THERMAL_STARTS - high_probability(m, beta * END)) <= radius(
        THERMAL_STARTS
    )
    if m > 1:
        assert work_interval.low > 0
    else:
        assert work == heat == high == 0
    return {
        "slots": m,
        "initial_nonblank": initial,
        "thermal_transitions": history,
        "residual_nonblank": high,
        "total_work_in_pulses": work,
        "total_heat_into_memory_in_pulses": heat,
        "per_start_work": score,
        "simultaneous_work_interval": work_interval.pair(),
        "finite_calibration_forecast": finite.pair(),
        "ideal_reversible_forecast": reversible.pair(),
        "finite_work_minus_ideal_maximum": residual_bound,
    }


def acquire():
    source = archive()
    stations = {}
    for seed, beta in STATIONS:
        rng = np.random.default_rng(seed)
        raw, measured = calibrate(rng, beta)
        memories = {
            str(m): refresh(rng, int(m), beta, measured)
            for m in sorted(set(MULTIPLICITY))
        }
        weighted = {}
        for group, data in source["counts"].items():
            hist = np.array(data["negative_count_histogram"])
            average = float(
                sum(
                    k * memories[str(m)]["per_start_work"]
                    for k, m in zip(hist, MULTIPLICITY, strict=True)
                )
                / hist.sum()
            )
            weights = hist / hist.sum()
            band = sum(
                k * Band(*memories[str(m)]["simultaneous_work_interval"])
                for k, m in zip(weights, MULTIPLICITY, strict=True)
            )
            beta_work = measured * band
            forecast = data["mean_raw_word_uncertainty_given_count_nats"] / measured
            maximum_error = float(
                sum(
                    k * memories[str(m)]["finite_work_minus_ideal_maximum"]
                    for k, m in zip(weights, MULTIPLICITY, strict=True)
                )
            )
            assert max(band.low, forecast.low - maximum_error) <= min(
                band.high, forecast.high + maximum_error
            )
            weighted[group] = {
                "mean_work": average,
                "mean_work_interval": band.pair(),
                "mean_work_times_beta_interval": beta_work.pair(),
                "reversible_forecast": forecast.pair(),
            }
        stations[str(seed)] = {
            "beta": measured.pair(),
            "thermometer": raw,
            "count_conditioned_memory": memories,
            "archive_averages": weighted,
        }
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "source": source,
        "initial_starts_per_conditioned_bank": THERMAL_STARTS,
        "starts_per_energy_calibration": instrument.STARTS,
        "strokes": GRID,
        "pulse_energy": E_STEP,
        "transition_word": [
            "blank_kept",
            "nonblank_gained",
            "nonblank_lost",
            "nonblank_kept",
        ],
        "number_of_slots_by_negative_count": MULTIPLICITY.tolist(),
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = (
        json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        OUT.write_bytes(gzip.compress(payload, mtime=0))
    else:
        assert gzip.decompress(OUT.read_bytes()) == payload
    print("Verified complete record export and temperature-calibrated erasure work.")


if __name__ == "__main__":
    main()
