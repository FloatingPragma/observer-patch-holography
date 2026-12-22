"""Check phase and partner selectivity on the same archived neutral return."""

import argparse
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from .neutral_axis_leakage import recorded_turns
from .neutral_partner_return import WORDS, axes, enroll
from .neutral_phase_current import PAULI, TOL, move_axis


OUT = Path(__file__).with_name("neutral-partner-fidelity.json")
SHOTS = 2**28
CALIBRATION_SEEDS = (849109, 849119)
SEEDS = (849131, 849139)
PANELS = ("retained", "copied_route", "copied_neutral", "ordinary")
COINCIDENCE_SIGN = np.array([1, -1, -1, 1])
BELL = np.eye(2).ravel() / sqrt(2)
ANALYZERS = [
    [np.kron(np.eye(2) + a*axis, np.eye(2) + b*axis)/4 for a, b in WORDS]
    for axis in PAULI
]


def read_angles(gates, references, rng, radius):
    """Read both conjugate lines against a local axial phase reference."""
    probabilities = np.empty((2, 2, 2))
    for sector, (turn, (circles, phases, pole)) in enumerate(zip(gates, references, strict=True)):
        analyzers = np.stack([(pole[:, None] + alpha*circles)/sqrt(2) for alpha in (1, 1j)])
        signal = turn @ (pole[:, None] + circles)/sqrt(2)
        probabilities[sector] = abs(np.einsum("rct,ct->tr", analyzers.conj(), signal))**2
        np.testing.assert_allclose(2*probabilities[sector]-1, np.stack((np.cos(phases), np.sin(phases)), axis=1),
                                   atol=TOL, rtol=0)
    counts = rng.binomial(SHOTS, np.clip(probabilities, 0, 1))
    assert np.max(abs(counts/SHOTS - probabilities)) < radius
    quadratures = 2*counts/SHOTS - 1
    angles = np.arctan2(quadratures[:, :, 1], quadratures[:, :, 0])
    assert np.all(angles[:, 0] > 0) and np.all(angles[:, 1] < 0)
    return angles, counts.tolist()


def joint_branches(first, transit, neutral, partners, partner_index, mode):
    incoming = np.zeros((2, 6, 6), dtype=complex)
    # Local reference preparation is one half of a pair. Precompensation
    # uses the separately booked first-turn standards in the two sectors.
    source = first[:3, :3].conj().T @ neutral
    marked = first[3:, 3:].conj().T @ partners[:, partner_index]
    incoming[:, :3, 3:] = np.einsum("ia,j->aij", source, marked)/sqrt(2)
    result = []
    for s, t in WORDS:
        if mode == "ordinary":
            initial = [incoming/sqrt(2)]
        elif mode == "copied_route":
            initial = [incoming/2, s*incoming.swapaxes(1, 2)/2]
        else:
            initial = [(incoming + s*incoming.swapaxes(1, 2))/2]
        density = np.zeros((4, 4), dtype=complex)
        for kept in initial:
            delivered = move_axis(move_axis(kept, first, 1), first, 2)
            turned = move_axis(delivered, transit, 1)
            output = turned/sqrt(2) if mode == "ordinary" else (turned + t*turned.swapaxes(1, 2))/2
            # Read gain at port 8 and loss at port 9 before the second post.
            crossed = output[:, 3:, :3]
            tagged = np.einsum("aij,ik,jb->abk", crossed, partners.conj(), neutral.conj())
            wave = tagged[:, :, partner_index].ravel()
            np.testing.assert_allclose(np.linalg.norm(crossed)**2, np.linalg.norm(wave)**2, atol=TOL, rtol=0)
            density += np.outer(wave, wave.conj())
        result.append(np.diag(np.diag(density)) if mode == "copied_neutral" else density)
    return np.array(result)


def correction(angles, partner_index, s, t):
    amplitude = t*np.exp(1j*angles[0]) + s*np.exp(1j*angles[1, partner_index])
    assert np.min(abs(amplitude)) > .01
    return np.kron(np.eye(2), np.diag(amplitude.conj()/abs(amplitude)))


def readout(branches, angles, partner_index, rng, radius):
    corrected = []
    for (s, t), branch in zip(WORDS, branches, strict=True):
        rephase = correction(angles, partner_index, s, t)
        corrected.append(rephase @ branch @ rephase.conj().T)
    accept = np.trace(branches, axis1=1, axis2=2).real.sum()
    counts = []
    for analyzer in ANALYZERS:
        laws = [float(np.trace(branch @ effect).real) for branch in corrected for effect in analyzer]
        laws = np.clip([*laws, 1-accept], 0, 1)
        counts.append(rng.multinomial(SHOTS, laws / laws.sum()))
    records = {}
    for parity in (1, -1):
        selected = [i for i, (s, t) in enumerate(WORDS) if s*t == parity]
        kept = np.asarray(counts)[:, :16].reshape(3, 4, 4)[:, selected].sum(axis=1)
        probability_read = float(kept.sum(axis=1).mean()/SHOTS)
        x, y, z = kept @ COINCIDENCE_SIGN / SHOTS
        bell_read = (probability_read + x - y + z)/4
        density = sum(corrected[i] for i in selected)
        probability = float(density.trace().real)
        joint_bell = float(np.vdot(BELL, density @ BELL).real)
        assert abs(probability_read-probability) < radius and abs(bell_read-joint_bell) < radius
        tag_rates = 2*np.diag(density).real[[0, 3]]
        tag_reads = 2*np.asarray([kept[2, :2].sum(), kept[2, 2:].sum()])/SHOTS
        assert np.max(abs(tag_reads-tag_rates)) < 2*radius
        if probability > TOL:
            assert probability_read > radius
            records[str(parity)] = {
                "charge_rate_by_reference_Z_label": tag_reads.tolist(),
                "charge_rate_imbalance_lower": round(
                    max(0, (abs(tag_reads[0]-tag_reads[1])-4*radius)/(sum(tag_reads)+4*radius)), 12),
                "conditional_fidelity": round(joint_bell/probability, 12),
                "fidelity_lower": round(max(0, (bell_read-radius)/(probability_read+radius)), 12),
                "fidelity_upper": round(min(1, (bell_read+radius)/(probability_read-radius)), 12),
            }
    return {"counts_by_axis_then_sign_pair_then_double_click_and_refusal": np.asarray(counts).tolist(),
            "retained_fidelity_by_sign_product": records}


def branch_readings(branches, mode, neutral_phases, charged_phases, partner_index):
    """Use two charge rates to bound fidelity under any terminal unitary."""
    records = {}
    for parity in (1, -1):
        branch = sum(branches[i] for i, (s, t) in enumerate(WORDS) if s*t == parity)
        intensities = 2*np.diag(branch).real[[0, 3]]
        assert abs(np.trace(branch).real - intensities.sum()/2) < TOL
        if mode in ("retained", "copied_neutral"):
            expected = (1+parity*np.cos(neutral_phases-charged_phases[partner_index]))/4
        elif mode == "ordinary":
            expected = np.zeros(2)
        else:
            expected = np.full(2, 1/4)
        np.testing.assert_allclose(intensities, expected, atol=TOL, rtol=0)
        record = {"charge_and_tag_probability_by_neutral_launch": np.round(intensities, 12).tolist()}
        if intensities.sum() > TOL:
            imbalance = abs(intensities[0]-intensities[1])/intensities.sum()
            ceiling = .5 + np.sqrt(np.prod(intensities))/intensities.sum()
            np.testing.assert_allclose(imbalance**2+(2*ceiling-1)**2, 1, atol=TOL, rtol=0)
            record.update({"normalized_charge_rate_imbalance": round(float(imbalance), 12),
                           "fidelity_ceiling_from_two_charge_rates": round(float(ceiling), 12)})
        records[str(parity)] = record
    return records


def run():
    _, _, _, booking = enroll()
    dates = list(recorded_turns(booking))
    calibration_radius = sqrt(log(2*len(dates)*2*8/.005)/(2*SHOTS))
    # Count the admission and contrast for each setting, the two Z-label
    # readings, both parities and both independent banks.
    allocation = len(dates)*len(PANELS)*2*len(SEEDS)*(3*2+2)*2
    radius = sqrt(2*log(2*allocation/.005)/SHOTS)
    calibration_banks = [np.random.default_rng(seed) for seed in CALIBRATION_SEEDS]
    joint_banks = [np.random.default_rng(seed) for seed in SEEDS]
    rows = []
    for date, internal, shared, first, transit in dates:
        blocks = transit[:3, :3], transit[3:, 3:]
        references = [axes(block) for block in blocks]
        (clear, clear_phases, _), (mark, mark_phases, _) = references
        calibrated = [read_angles(blocks, references, rng, calibration_radius) for rng in calibration_banks]
        panels = {}
        for name in PANELS:
            settings = []
            for j in range(2):
                branches = joint_branches(first, transit, clear, mark, j, name)
                rates = branch_readings(branches, name, clear_phases, mark_phases, j)
                banks = [readout(branches, angles, j, rng, radius)
                         for (angles, _), rng in zip(calibrated, joint_banks, strict=True)]
                if name == "retained":
                    for bank in banks:
                        fidelity = bank["retained_fidelity_by_sign_product"]
                        assert fidelity["1"]["fidelity_lower"] > .99
                        assert fidelity["-1"]["fidelity_upper"] < .75
                        assert fidelity["-1"]["charge_rate_imbalance_lower"] > .89
                if name == "copied_neutral":
                    for bank in banks:
                        for outcome in bank["retained_fidelity_by_sign_product"].values():
                            assert outcome["conditional_fidelity"] == .5
                settings.append({"partner_orbital_tag": j, "sign_products": rates, "observer_banks": banks})
            panels[name] = settings
        rows.append({"sweep": date, "archive_first_internal_and_gateway_bytes": [internal, shared],
                     "calibration_counts_by_bank_sector_orbital_and_quadrature":
                         [count for _, count in calibrated],
                     "phase_estimates_rad_by_bank_sector_and_orbital":
                         [np.round(angles, 12).tolist() for angles, _ in calibrated],
                     "panels": panels})
    return {"booking": booking, "sign_pair_order": WORDS, "shots_per_offer": SHOTS,
            "calibration_seeds": CALIBRATION_SEEDS, "count_seeds": SEEDS,
            "probability_margin": round(radius, 12), "calibration_margin": round(calibration_radius, 12),
            "dates": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(record)
    elif json.loads(record) != json.loads(OUT.read_text()):
        raise SystemExit("Joint neutral and partner records differ from the receipt")
    print("Verified phase and marked-partner selection at all eight archived bookings.")
