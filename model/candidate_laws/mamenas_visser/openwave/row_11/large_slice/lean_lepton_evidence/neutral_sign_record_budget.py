"""Resolve which neutral sign records may be released before the coherent analyzer."""

import argparse
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from .neutral_sign_eraser import (
    ANALYZERS, CALIBRATION_SEEDS, COINCIDENCE_SIGN, TOL, WORDS, amplitudes, axes,
    enroll, exact_rates, matching_contrast, read_angles, recorded_turns, set_attenuation,
)


OUT = Path(__file__).with_name("neutral-sign-record-budget.json")
SHOTS = 2**28
SEEDS = (705619, 705641)
BITS = np.array(WORDS)
PRODUCT = BITS.prod(axis=1)
PUBLIC_GROUPS = {
    "no_record": np.ones(len(WORDS), dtype=int),
    "first_sign": BITS[:, 0],
    "second_sign": BITS[:, 1],
    "sign_product": PRODUCT,
    "both_signs": np.arange(len(WORDS)),
}
MONITORS = {"partial_15_16": (15 / 16, 15 / 16), "partial_3_4": (3 / 4, 3 / 4)}


def outcome_densities(weighted):
    """Present coherent sums for each distinct outcome of a retained read."""
    result = {}
    for mode, groups in PUBLIC_GROUPS.items():
        result[mode] = []
        for number in sorted(set(groups)):
            wave = weighted[groups == number].sum(axis=0)
            result[mode].append(np.outer(wave, wave.conj()))
    ideal = result["no_record"][0]
    full = sum(result["both_signs"])
    for mode in ("first_sign", "second_sign"):
        np.testing.assert_allclose(result[mode], [ideal / 4, ideal / 4], atol=TOL, rtol=0)
    np.testing.assert_allclose(sum(result["sign_product"]), 2 * full, atol=TOL, rtol=0)
    # Two parity amplitudes diagonalize the explicit two-bit Gram law.
    other = (weighted * PRODUCT[:, None]).sum(axis=0)
    reversed_density = np.outer(other, other.conj())
    np.testing.assert_allclose(full, (ideal + reversed_density) / 4, atol=TOL, rtol=0)
    np.testing.assert_allclose(exact_rates(ideal), exact_rates(reversed_density), atol=TOL, rtol=0)
    for mode, (first, second) in MONITORS.items():
        gram = np.where(BITS[:, None] == BITS[None, :], 1, [first, second]).prod(axis=2)
        np.linalg.cholesky(gram)
        density = weighted.T @ gram @ weighted.conj()
        expected = ((1 + first) * (1 + second) * ideal +
                    (1 - first) * (1 - second) * reversed_density) / 4
        np.testing.assert_allclose(density, expected, atol=TOL, rtol=0)
        result[mode] = [density]
    return result


def phase_correct(densities, angles, partner, r):
    expected = np.exp(1j * angles[0]) - r * np.exp(1j * angles[1, partner])
    operator = np.kron(np.eye(2), np.diag(expected.conj() / abs(expected)))
    return [operator @ density @ operator.conj().T for density in densities]


def read(densities, rng, log_budget):
    trials = []
    for settings in ANALYZERS:
        values = np.array([[np.trace(density @ effect).real for effect in settings]
                           for density in densities])
        probabilities = np.clip(np.r_[values.ravel(), 1 - values.sum()], 0, 1)
        trials.append(rng.multinomial(SHOTS, probabilities / probabilities.sum()))
    trials = np.asarray(trials, dtype=np.int64)
    groups = trials[:, :-1].reshape(3, len(densities), 4)
    joined = np.concatenate([groups.sum(axis=1, keepdims=True), groups], axis=1)
    kept = joined.sum(axis=2)
    signs = (joined @ COINCIDENCE_SIGN) / kept
    fidelity = (1 + signs[0] - signs[1] + signs[2]) / 4
    error = np.sqrt(2 * log_budget / kept).sum(axis=0) / 4
    pooled = sum(densities)
    exact = [.5 + item[0, 3].real / item.trace().real for item in [pooled, *densities]]
    np.testing.assert_array_less(abs(fidelity - exact), error)
    rates = 2 * joined[2, 0, [0, 3]] / SHOTS
    return {
        "clicks_by_xx_yy_zz_and_read_group_then_refusal": trials.tolist(),
        "fidelity_intervals_pooled_then_each_record": np.round(
            np.stack((np.maximum(fidelity - error, 0), np.minimum(fidelity + error, 1)), axis=1),
            12,
        ).tolist(),
        "pooled_charge_rates": rates.tolist(),
    }


def compare_ports(first, transit, references, r, calibrations, rngs, log_budget, rate_error):
    neutral, charged = [reference[0] for reference in references]
    port = np.array([t - r * s for s, t in WORDS]) / (2 * sqrt(1 + r**2))
    stocks = [outcome_densities(port[:, None] * amplitudes(first, transit, neutral, charged, partner))
              for partner in range(2)]
    result = {}
    for mode in stocks[0]:
        channel = [stock[mode] for stock in stocks]
        exact = np.asarray([exact_rates(sum(densities)) for densities in channel])
        best = [.5 + abs(sum(densities)[0, 3]) / sum(densities).trace().real for densities in channel]
        banks = []
        for rng, (angles, _) in zip(rngs, calibrations, strict=True):
            panels = [read(phase_correct(densities, angles, partner, r), rng, log_budget)
                      for partner, densities in enumerate(channel)]
            rates = np.asarray([panel["pooled_charge_rates"] for panel in panels])
            np.testing.assert_allclose(rates, exact, atol=rate_error, rtol=0)
            difference = rates[0, 1] + rates[1, 0] - rates[0, 0] - rates[1, 1]
            total = rates.sum()
            assert difference > 4 * rate_error and total > 4 * rate_error
            bounds = [(difference - 4 * rate_error) / (total + 4 * rate_error),
                      (difference + 4 * rate_error) / (total - 4 * rate_error)]
            banks.append({"partners": panels, "signed_partner_contrast_interval": np.round(bounds, 12).tolist()})
        result[mode] = {
            "exact_pooled_rates_by_partner_and_neutral_line": np.round(exact, 12).tolist(),
            "exact_contrast": round(matching_contrast(exact), 12),
            "exact_best_pooled_fidelity_under_phase_correction": np.round(best, 12).tolist(),
            "banks": banks,
        }
    compare_modes(result)
    return result


def compare_modes(result):
    reference = result["no_record"]["exact_pooled_rates_by_partner_and_neutral_line"]
    for mode, record in result.items():
        if mode in PUBLIC_GROUPS:
            scale = .5 if mode in ("first_sign", "second_sign", "both_signs") else 1
        else:
            first, second = MONITORS[mode]
            scale = (1 + first * second) / 2
        np.testing.assert_allclose(record["exact_pooled_rates_by_partner_and_neutral_line"],
                                   scale * np.asarray(reference), atol=TOL, rtol=0)
        for bank in record["banks"]:
            assert bank["signed_partner_contrast_interval"][0] > .028
            if mode in ("first_sign", "second_sign"):
                assert bank["signed_partner_contrast_interval"][0] > .034
            for panel in bank["partners"]:
                intervals = panel["fidelity_intervals_pooled_then_each_record"]
                if mode in ("first_sign", "second_sign"):
                    assert all(lower > .9917 for lower, _ in intervals)
                if mode in ("sign_product", "both_signs"):
                    assert intervals[0][1] < .93
                if mode == "partial_15_16":
                    assert intervals[0][0] > .9917


def run():
    _, _, _, booking = enroll()
    dates = list(recorded_turns(booking))
    panels = len(dates) * (len(PUBLIC_GROUPS) + len(MONITORS)) * 2 * len(SEEDS)
    phase_budget = log(2 * 3 * 5 * panels / .004)
    rate_error = sqrt(2 * log(2 * 2 * panels / .004) / SHOTS)
    angle_error = sqrt(log(2 * 8 * len(dates) * len(SEEDS) / .002) / (2 * SHOTS))
    calibration_rngs = [np.random.default_rng(seed) for seed in CALIBRATION_SEEDS]
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    rows = []
    for sweep, internal, gateway, first, transit in dates:
        gates = [transit[:3, :3], transit[3:, 3:]]
        references = [axes(gate) for gate in gates]
        calibrations = [read_angles(gates, references, rng, angle_error) for rng in calibration_rngs]
        if sweep == 1:
            r = set_attenuation([angles for angles, _ in calibrations])
            assert r == 55 / 256
        rows.append({
            "sweep": sweep,
            "original_first_internal_and_gateway_bytes": [internal, gateway],
            "calibration_counts": [counts for _, counts in calibrations],
            "modes": compare_ports(first, transit, references, r, calibrations, rngs, phase_budget, rate_error),
        })
    return {
        "booking": booking, "splitter_attenuation": r,
        "public_record_order_by_mode": {mode: sorted(np.unique(groups).tolist()) for mode, groups in PUBLIC_GROUPS.items()},
        "independent_monitor_overlaps": MONITORS, "reference_calibration_seeds": CALIBRATION_SEEDS,
        "coincidence_bank_seeds": SEEDS, "starts_per_bank": SHOTS, "rate_margin": round(rate_error, 12),
        "phase_union_log_factor": round(phase_budget, 12), "sweeps": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(encoded)
    elif json.loads(encoded) != json.loads(OUT.read_text()):
        raise SystemExit("Neutral record-budget comparison differs from the receipt")
    print("Verified forward charge and neutral fidelity while releasing one exchange sign.")
