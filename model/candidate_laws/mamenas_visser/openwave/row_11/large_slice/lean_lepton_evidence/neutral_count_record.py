"""Compare a joint sign tally with and without coherent return of padding records."""

import argparse
import json
from math import comb, log, sqrt
from pathlib import Path

import numpy as np

from .neutral_sign_eraser import (
    ANALYZERS, CALIBRATION_SEEDS, COINCIDENCE_SIGN, TOL, WORDS, amplitudes, axes, enroll,
    exact_rates, matching_contrast, read_angles, recorded_turns, set_attenuation,
)


OUT = Path(__file__).with_name("neutral-count-record.json")
PADDING = (0, 6, 14)
SEEDS = (841707, 841711)
SHOTS = 2**28
SIGNS = np.array(WORDS)
LIVE_COUNTS = (SIGNS < 0).sum(axis=1)


def shifted_counts(padding):
    count = np.array([comb(padding, n)/2**padding for n in range(padding+1)])
    distribution = np.zeros((padding+3, 4))
    for branch, n in enumerate(LIVE_COUNTS):
        distribution[n:n+padding+1, branch] = count
    np.testing.assert_allclose(distribution.sum(axis=0), 1, atol=TOL, rtol=0)
    return distribution


def density_records(weighted, distribution):
    waves = np.sqrt(distribution) @ weighted
    only_total = np.einsum("ki,kj->kij", waves, waves.conj())
    with_side = np.zeros_like(only_total)
    for count in range(3):
        side_bins = LIVE_COUNTS == count
        combined = weighted[side_bins].sum(axis=0)
        probabilities = distribution[:, side_bins][:, 0]
        with_side += probabilities[:, None, None] * np.outer(combined, combined.conj())
    return only_total, with_side


def corrected(densities, angles, partner, distribution, port):
    clear = np.exp(1j * angles[0])
    mark = np.exp(1j * angles[1, partner])
    first, second = SIGNS.T
    reference = port[:, None] * (second[:, None] * clear + first[:, None] * mark)
    coherent = np.sqrt(distribution) @ reference
    assert np.min(abs(coherent)) > 1e-9
    phases = coherent.conj() / abs(coherent)
    phase_each = np.concatenate((phases, phases), axis=1)
    return densities * phase_each[:, :, None] * phase_each[:, None, :].conj()


def read(densities, rng, phase_log):
    rows = []
    for settings in ANALYZERS:
        law = [np.trace(density @ effect).real for density in densities for effect in settings]
        probabilities = np.clip([*law, 1 - sum(law)], 0, 1)
        rows.append(rng.multinomial(SHOTS, probabilities / probabilities.sum()))
    rows = np.array(rows)
    by_total = rows[:, :-1].reshape(3, len(densities), 4)
    pooled = by_total.sum(axis=1)
    kept = pooled.sum(axis=1)
    signed = pooled @ COINCIDENCE_SIGN / kept
    fidelity = (1 + signed[0] - signed[1] + signed[2]) / 4
    error = np.sqrt(2 * phase_log / kept).sum() / 4
    reference = sum(densities)
    ideal = .5 + reference[0, 3].real / reference.trace().real
    assert abs(fidelity - ideal) < error
    return {
        "coincidences_by_setting_and_tally_then_refusal": rows.tolist(),
        "pooled_charge_rates": (2 * pooled[2, [0, 3]] / SHOTS).tolist(),
        "pooled_fidelity_interval": np.round([max(0, fidelity-error), min(1, fidelity+error)], 12).tolist(),
    }


def best_fidelity(densities):
    return .5 + abs(densities[:, 0, 3]).sum() / np.trace(densities, axis1=1, axis2=2).real.sum()


def compare(words, port, calibrations, rngs, phase_log, rate_error):
    result = {}
    copied_without_pad = None
    for count in PADDING:
        distribution = shifted_counts(count)
        pair = [density_records(word, distribution) for word in words]
        if count == 0:
            for only_total, with_side in pair:
                np.testing.assert_allclose(only_total, with_side, atol=TOL, rtol=0)
            copied_without_pad = [side.sum(axis=0) for _, side in pair]
            # Reading both the total and the padding recovers the live count.
            # Subdivision by independently drawn padding cannot improve the
            # per-live-count optimum.
            both_records_bound = [best_fidelity(side) for _, side in pair]
        for (_, side), no_pad in zip(pair, copied_without_pad, strict=True):
            np.testing.assert_allclose(side.sum(axis=0), no_pad, atol=TOL, rtol=0)
        modes = {}
        for idx, mode in enumerate(("coherent_padding_return", "copied_padding")):
            densities = [item[idx] for item in pair]
            rates = np.array([exact_rates(item.sum(axis=0)) for item in densities])
            best = [best_fidelity(item) for item in densities]
            banks = []
            for (angles, _), rng in zip(calibrations, rngs, strict=True):
                records = [read(corrected(items, angles, j, distribution, port), rng, phase_log)
                           for j, items in enumerate(densities)]
                measured = np.array([record["pooled_charge_rates"] for record in records])
                np.testing.assert_allclose(measured, rates, atol=rate_error, rtol=0)
                total = measured.sum()
                assert total > 4 * rate_error
                contrast = measured[0, 1] + measured[1, 0] - measured[0, 0] - measured[1, 1]
                ratios = [(contrast + number*4*rate_error) / (total + denominator*4*rate_error)
                          for number in (-1, 1) for denominator in (-1, 1)]
                banks.append({"partners": records, "signed_partner_contrast_interval":
                              np.round([min(ratios), max(ratios)], 12).tolist()})
            modes[mode] = {
                "best_fidelity_with_separate_phase_per_tally": np.round(best, 12).tolist(),
                "exact_pooled_charge_rates": np.round(rates, 12).tolist(),
                "exact_signed_contrast": round(matching_contrast(rates), 12),
                "banks": banks,
            }
        result[str(count)] = modes
    return result, both_records_bound


def check_held(result, both_records_bound):
    for padding, floor in (("6", .988), ("14", .9907)):
        for bank in result[padding]["coherent_padding_return"]["banks"]:
            assert bank["signed_partner_contrast_interval"][0] > .04
            assert all(partner["pooled_fidelity_interval"][0] > floor for partner in bank["partners"])
        copied = result[padding]["copied_padding"]
        assert max(copied["best_fidelity_with_separate_phase_per_tally"]) < .931
    assert max(both_records_bound) < .946


def run():
    _, _, _, booking = enroll()
    dates = list(recorded_turns(booking))
    panels = len(dates) * len(PADDING) * len(SEEDS) * 2 * 2
    phase_log = log(2 * 3 * panels / .004)
    rate_error = sqrt(2 * log(2 * 2 * panels / .004) / SHOTS)
    angle_error = sqrt(log(2 * 8 * len(dates) * len(SEEDS) / .002) / (2 * SHOTS))
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    clock_rngs = [np.random.default_rng(seed) for seed in CALIBRATION_SEEDS]
    records = []
    for sweep, internal, gateway, first, transit in dates:
        blocks = [transit[:3, :3], transit[3:, 3:]]
        references = [axes(block) for block in blocks]
        calibrations = [read_angles(blocks, references, rng, angle_error) for rng in clock_rngs]
        if sweep == 1:
            r = set_attenuation([angles for angles, _ in calibrations])
            assert r == 55/256
            port = np.array([t - r*s for s, t in WORDS]) / (2*sqrt(1+r**2))
        neutral, charged = [ref[0] for ref in references]
        words = [port[:, None] * amplitudes(first, transit, neutral, charged, j) for j in range(2)]
        result, both_records_bound = compare(words, port, calibrations, rngs, phase_log, rate_error)
        if sweep > 1:
            check_held(result, both_records_bound)
        records.append({"sweep": sweep, "internal_and_gateway_bytes": [internal, gateway],
                        "independent_calibration_counts": [counts for _, counts in calibrations],
                        "fidelity_ceiling_when_total_and_padding_both_available":
                            np.round(both_records_bound, 12).tolist(),
                        "by_padding_offers": result})
    return {"booking": booking, "analyzer_attenuation": r, "starts_per_bank": SHOTS, "bank_seeds": SEEDS,
            "calibration_seeds": CALIBRATION_SEEDS, "charge_rate_radius": round(rate_error, 12),
            "sweeps": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(record)
    elif json.loads(record) != json.loads(OUT.read_text()):
        raise SystemExit("Neutral count-record comparison differs from the receipt")
    print("Verified held charge and phase with an eight-offer public tally and with copied padding.")
