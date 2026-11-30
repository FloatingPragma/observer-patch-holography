"""Compare native sign bytes with repeat and coherent-retention instruments."""

import argparse
from hashlib import sha256
import json
from math import comb, sqrt
from pathlib import Path

import numpy as np

from ..neutral_count_record import SIGNS, best_fidelity, corrected
from ..neutral_current import archive, booked_words, law, reciprocal, recorded_owners, sim
from ..neutral_sign_eraser import (
    ANALYZERS, COINCIDENCE_SIGN, TOL, WORDS, amplitudes, axes, enroll, exact_rates, matching_contrast, recorded_turns,
)


RECEIPT = Path(__file__).with_name("receipt.json")
CALIBRATION = Path(__file__).parents[1] / "neutral-count-record.json"


def archived_mixed_words():
    center, *peers = recorded_owners()
    archive.replay_owner(center)
    draw = sim.wide_draws(202)
    rows = []
    for slot, (port, pair) in enumerate(center["gateways"]):
        if center["sector_word"] & (1 << port):
            continue
        peer, peer_port, back = reciprocal(center, slot, peers)
        if peer["sector_word"] & (1 << peer_port):
            continue
        for count in range(sim.SHOTS + 1):
            np.testing.assert_allclose(sim.rotation(*pair, count), np.eye(6), atol=TOL, rtol=0)
        archive.replay_owner(peer)
        bank = booked_words(peer)
        np.testing.assert_array_equal(booked_words(center)[:, 30 + slot], bank[:, 30 + back])
        seams = [i for i, edge in enumerate(law.LABELLING) if peer_port in edge]
        words = []
        for date in range(1, len(bank)):
            seam = seams[-1] if date % 2 else seams[0]
            a, b = law.LABELLING[seam]
            partner = b if a == peer_port else a
            if not peer["sector_word"] & (1 << partner):
                continue
            byte = bank[date, seam]
            fresh = draw(date, sim.INTERNAL, seam, (int(peer["owner"]),), sim.SHOTS)[0]
            np.testing.assert_equal(np.packbits(fresh < .5, bitorder="little")[0], byte)
            words.append(byte)
        bits = np.unpackbits(np.asarray(words, dtype=np.uint8)[:, None], axis=1, bitorder="little")
        bins = np.bincount(bits.sum(axis=1).astype(int), minlength=9)
        discordance = (bits[:, :, None] != bits[:, None, :]).sum(axis=0)
        assert np.all(discordance[np.triu_indices(8, 1)] > 0)
        rows.append({"peer_row": peer["reported_row"], "ports": [port, peer_port],
                     "word_sha256_in_appointment_order": sha256(bytes(words)).hexdigest(),
                     "eligible": len(words), "clear_partner": len(bank) - 1 - len(words),
                     "archive_end": 1, "minus_count_histogram": bins.tolist(),
                     "discordant_words": int(bins[1:-1].sum()),
                     "paired_slot_discordances": discordance.tolist()})
    assert len(rows) == 2 and sum(row["eligible"] for row in rows) == 1498
    return rows


def separated_counts():
    """Each posted count includes one live sign and seven independent offers."""
    slot_counts = np.zeros((9, 2))
    shape = [comb(7, k)/128 for k in range(8)]
    slot_counts[:8, 0] = shape
    slot_counts[1:, 1] = shape
    first, second = (SIGNS < 0).astype(int).T
    distribution = (slot_counts[:, None, first] * slot_counts[None, :, second]).reshape(81, 4)
    np.testing.assert_allclose(distribution.sum(axis=0), 1, atol=TOL, rtol=0)
    return distribution


def detector_records(densities):
    outcomes = np.array([np.einsum("qij,kji->qk", densities, effects).real for effects in ANALYZERS])
    accept = densities.trace(axis1=1, axis2=2).real.sum()
    assert 0 < accept < 1
    np.testing.assert_allclose(outcomes.sum(axis=(1, 2)), accept, atol=TOL, rtol=0)
    by_count = np.round(outcomes, 12).tolist()
    pooled = outcomes.sum(axis=1)
    signs = pooled @ COINCIDENCE_SIGN / accept
    fidelity = (1 + signs[0] - signs[1] + signs[2])/4
    return {"count_pair_laws_sha256": sha256(json.dumps(by_count, separators=(",", ":")).encode()).hexdigest(),
            "pooled_coincidences_by_axis": np.round(pooled, 12).tolist(),
            "fidelity_using_independent_clock_calibration": round(float(fidelity), 12),
            "refusal_probability": round(float(1 - accept), 12)}


def prepared_comparison():
    receipt = json.loads(CALIBRATION.read_bytes())
    attenuation = receipt["analyzer_attenuation"]
    assert attenuation == 55/256
    distribution = separated_counts()
    splitter = np.array([t - attenuation*s for s, t in WORDS])/(2*sqrt(1 + attenuation**2))
    _, _, _, booking = enroll()
    assert booking == receipt["booking"]
    result = []
    for (date, internal, gateway, first, transit), saved in zip(recorded_turns(booking), receipt["sweeps"], strict=True):
        assert (date, internal, gateway) == (saved["sweep"], *saved["internal_and_gateway_bytes"])
        references = [axes(turn) for turn in (transit[:3, :3], transit[3:, 3:])]
        neutral, charged = [ref[0] for ref in references]
        calibration = 2 * np.asarray(saved["independent_calibration_counts"]) / receipt["starts_per_bank"] - 1
        angles = np.arctan2(calibration[..., 1], calibration[..., 0])
        rates = [[], []]
        partners = []
        for slot in range(2):
            weighted = splitter[:, None] * amplitudes(first, transit, neutral, charged, slot)
            waves = np.sqrt(distribution) @ weighted
            coherent = np.einsum("qi,qj->qij", waves, waves.conj())
            by_sign = np.einsum("qi,qj->qij", weighted, weighted.conj())
            copied_counts = np.einsum("qs,sij->qij", distribution, by_sign)
            # All full-word records in a given sign pair differ by a scalar
            # padding probability. This leaves their normalized Bell laws equal.
            panels = []
            for rate, density in zip(rates, (coherent, copied_counts), strict=True):
                rate.append(exact_rates(density.sum(axis=0)))
                panels.append([detector_records(corrected(density, bench, slot, distribution, splitter))
                               for bench in angles])
            partners.append({
                "best_fidelity_coherent_padding": round(float(best_fidelity(coherent)), 12),
                "best_fidelity_full_word_phase_correction": round(float(best_fidelity(by_sign)), 12),
                "coincidences_by_count_only_then_copied_word_control": panels,
            })
        coherent_rates, copied_rates = np.asarray(rates)
        np.testing.assert_allclose(coherent_rates / coherent_rates.sum(), copied_rates / copied_rates.sum(),
                                   atol=TOL, rtol=0)
        result.append({"sweep": date, "native_internal_and_gateway_bytes": [internal, gateway],
                       "partners": partners, "contrasts_count_only_then_copied": [
                           round(matching_contrast(np.asarray(rate)), 12) for rate in rates]})
    return result


def run():
    native = archived_mixed_words()
    prepared = prepared_comparison()
    assert sum(row["discordant_words"] for row in native) > 1400
    assert all(p["best_fidelity_coherent_padding"] > p["best_fidelity_full_word_phase_correction"]
               for row in prepared[1:] for p in row["partners"])
    return {"original_observer_bank_sha256": sha256(archive.RECEIPT.read_bytes()).hexdigest(),
            "prepared_calibration_sha256": sha256(CALIBRATION.read_bytes()).hexdigest(),
            "expected_minus_count_fresh_probabilities": [comb(8, k)/256 for k in range(9)],
            "expected_minus_count_repeat_probabilities": [.5] + [0]*7 + [.5],
            "original_mixed_words": native, "prepared_separate_postings": prepared}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run()
    if args.write:
        RECEIPT.write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    elif report != json.loads(RECEIPT.read_bytes()):
        raise SystemExit("Native sign-word result differs from the receipt")
    print("Verified archived mixed sign words and the matched coherent-replay controls.")
