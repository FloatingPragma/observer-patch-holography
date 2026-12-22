"""Compare matching charge rates and neutral phase before copying the sign labels."""

import argparse
import json
from math import cos, log, sin, sqrt
from pathlib import Path

import numpy as np

from .neutral_partner_fidelity import (
    ANALYZERS, COINCIDENCE_SIGN, TOL, WORDS, axes, enroll, move_axis, read_angles, recorded_turns,
)


OUT = Path(__file__).with_name("neutral-sign-eraser.json")
SHOTS = 2**28
SEEDS = (309427, 309433)
CALIBRATION_SEEDS = (309439, 309461)
MODES = ("coherent", "one_route", "copied_signs", "copied_neutral")
TARGET = 1 / 8


def set_attenuation(angles):
    """Use the first booking to set one splitter for both tags and all later bookings."""
    a, b = np.mean(angles, axis=0)[:, 0]
    scaled = cos(a) * cos(b) + sin(a) * sin(b) / TARGET
    assert scaled > 1
    return round(4096 / (scaled + sqrt(scaled**2 - 1))) / 4096


def amplitudes(first, transit, neutral, charged, partner):
    """Return the four unnormalized amplitudes before copying either sign."""
    stocks = np.zeros((2, 6, 6), dtype=complex)
    source = first[:3, :3].conj().T @ neutral
    marked = first[3:, 3:].conj().T @ charged[:, partner]
    stocks[:, :3, 3:] = np.einsum("ia,j->aij", source, marked) / sqrt(2)
    branches = []
    for s, t in WORDS:
        retained = (stocks + s * stocks.swapaxes(1, 2)) / 2
        delivered = move_axis(move_axis(retained, first, 1), first, 2)
        turned = move_axis(delivered, transit, 1)
        returned = (turned + t * turned.swapaxes(1, 2)) / 2
        crossed = returned[:, 3:, :3]
        tagged = np.einsum("aij,ik,jb->abk", crossed, charged.conj(), neutral.conj())
        branch = tagged[:, :, partner].ravel()
        np.testing.assert_allclose(np.linalg.norm(crossed)**2, np.linalg.norm(branch)**2, atol=TOL, rtol=0)
        branches.append(branch)
    return np.array(branches)


def read_density(branches, attenuation, mode, angles, partner):
    r = 0 if mode == "one_route" else attenuation
    port = np.array([t - r * s for s, t in WORDS]) / (2 * sqrt(1 + r**2))
    np.testing.assert_allclose(port @ port, 1, atol=TOL, rtol=0)
    weighted = port[:, None] * branches
    if mode == "copied_signs":
        density = weighted.T @ weighted.conj()
    else:
        wave = weighted.sum(axis=0)
        density = np.outer(wave, wave.conj())
    if mode == "copied_neutral":
        density = np.diag(np.diag(density))
    correction = np.exp(1j * angles[0]) - r * np.exp(1j * angles[1, partner])
    phase = correction.conj() / abs(correction)
    operator = np.kron(np.eye(2), np.diag(phase))
    return operator @ density @ operator.conj().T


def exact_rates(density):
    return 2 * np.diag(density).real[[0, 3]]


def matching_contrast(rates):
    same = rates[0, 0] + rates[1, 1]
    crossed = rates[0, 1] + rates[1, 0]
    return float((crossed - same) / (same + crossed))


def read(density, rng, phase_budget):
    offer_probability = density.trace().real
    counts = []
    for effects in ANALYZERS:
        probabilities = [float(np.trace(density @ effect).real) for effect in effects]
        law = np.clip([*probabilities, 1 - offer_probability], 0, 1)
        counts.append(rng.multinomial(SHOTS, law / law.sum()))
    records = np.asarray(counts)
    kept = records[:, :4].sum(axis=1)
    signs = (records[:, :4] @ COINCIDENCE_SIGN) / kept
    fidelity = (1 + signs[0] - signs[1] + signs[2]) / 4
    error = float(np.sqrt(2 * phase_budget / kept).sum() / 4)
    rates = 2 * np.array([records[2, :2].sum(), records[2, 2:4].sum()]) / SHOTS
    exact = ((density[0, 0] + density[3, 3]).real / 2 + density[0, 3].real) / offer_probability
    assert abs(fidelity - exact) <= error
    return {
        "clicks_then_refusals_by_xx_yy_zz": records.tolist(),
        "charge_rates_by_neutral_line": rates.tolist(),
        "conditional_fidelity": round(float(fidelity), 12),
        "conditional_fidelity_lower": round(max(0, fidelity - error), 12),
        "conditional_fidelity_upper": round(min(1, fidelity + error), 12),
    }


def measured_mode(branches, r, mode, phases, calibrations, rngs, phase_budget, rate_error):
    exact, banks = [], []
    for j, branch in enumerate(branches):
        density = read_density(branch, r, mode, phases, j)
        exact.append(exact_rates(density))
    exact = np.asarray(exact)
    for (angles, _), rng in zip(calibrations, rngs, strict=True):
        records = [read(read_density(branch, r, mode, angles, j), rng, phase_budget)
                   for j, branch in enumerate(branches)]
        rates = np.array([record["charge_rates_by_neutral_line"] for record in records])
        np.testing.assert_allclose(rates, exact, atol=rate_error, rtol=0)
        delta = rates[0, 1] + rates[1, 0] - rates[0, 0] - rates[1, 1]
        total = rates.sum()
        assert total > 4 * rate_error
        ratios = [numerator / denominator
                  for numerator in (delta - 4 * rate_error, delta + 4 * rate_error)
                  for denominator in (total - 4 * rate_error, total + 4 * rate_error)]
        bounds = [min(ratios), max(ratios)]
        banks.append({"partner_reads": records, "signed_matching_contrast_bounds": np.round(bounds, 12).tolist()})
    return {"exact_charge_rates_by_partner_then_neutral_line": np.round(exact, 12).tolist(),
            "exact_signed_matching_contrast": round(matching_contrast(exact), 12), "banks": banks}


def run():
    _, _, _, booking = enroll()
    dates = list(recorded_turns(booking))
    calibrators = [np.random.default_rng(seed) for seed in CALIBRATION_SEEDS]
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    measurements = len(dates) * len(SEEDS) * len(MODES) * 2
    phase_budget = log(2 * 3 * measurements / .004)
    rate_error = sqrt(2 * log(2 * 2 * measurements / .004) / SHOTS)
    angle_error = sqrt(log(2 * 8 * len(dates) * len(SEEDS) / .002) / (2 * SHOTS))
    sweeps = []
    for date, internal, gateway, first, transit in dates:
        gates = [transit[:3, :3], transit[3:, 3:]]
        references = [axes(gate) for gate in gates]
        (neutral, a, _), (charged, b, _) = references
        calibrations = [read_angles(gates, references, rng, angle_error) for rng in calibrators]
        if date == 1:
            attenuation = set_attenuation([angles for angles, _ in calibrations])
        phases = np.stack((a, b))
        branches = [amplitudes(first, transit, neutral, charged, j) for j in range(2)]
        for j, rows in enumerate(branches):
            expected = [np.diag((t * np.exp(1j * a) + s * np.exp(1j * b[j])) / (4 * sqrt(2))).ravel()
                        for s, t in WORDS]
            np.testing.assert_allclose(rows, expected, atol=TOL, rtol=0)
        modes = {mode: measured_mode(branches, attenuation, mode, phases, calibrations, rngs, phase_budget, rate_error)
                 for mode in MODES}
        assert abs(modes["one_route"]["exact_signed_matching_contrast"]) < TOL
        expected_rates = abs(np.exp(1j * a[None, :]) - attenuation * np.exp(1j * b[:, None]))**2
        expected_rates /= 4 * (1 + attenuation**2)
        for mode, scale in (("coherent", 1), ("copied_signs", .5), ("copied_neutral", 1)):
            np.testing.assert_allclose(modes[mode]["exact_charge_rates_by_partner_then_neutral_line"],
                                       scale * expected_rates, atol=TOL, rtol=0)
        assert abs(modes["coherent"]["exact_signed_matching_contrast"]
                   - modes["copied_neutral"]["exact_signed_matching_contrast"]) < TOL
        for coherent, copied in zip(modes["coherent"]["banks"], modes["copied_neutral"]["banks"], strict=True):
            assert coherent["signed_matching_contrast_bounds"][0] > .025
            assert all(record["conditional_fidelity_lower"] > .99 for record in coherent["partner_reads"])
            assert all(record["conditional_fidelity_upper"] < .51 for record in copied["partner_reads"])
        sweeps.append({"sweep": date, "archive_first_internal_and_gateway_bytes": [internal, gateway],
                       "calibration_counts": [counts for _, counts in calibrations], "modes": modes})
    return {"booking": booking, "splitter_attenuation": attenuation, "first_booking_contrast_target": TARGET,
            "analyzer_shots_per_bank": SHOTS, "bank_seeds": SEEDS, "calibration_seeds": CALIBRATION_SEEDS,
            "rate_margin": round(rate_error, 12), "phase_union_log_factor": round(phase_budget, 12), "sweeps": sweeps}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(data)
    elif json.loads(data) != json.loads(OUT.read_text()):
        raise SystemExit("Coherent sign and neutral records differ from the receipt")
    print("Verified tag-matching rates and high neutral fidelity on the same prepared arrivals.")
