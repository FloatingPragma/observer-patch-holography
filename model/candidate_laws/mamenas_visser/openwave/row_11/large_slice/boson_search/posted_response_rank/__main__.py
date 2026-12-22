"""Read two independent source rotations on the held marked optical gateway."""

import argparse
from hashlib import sha256
import json
from math import comb, cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import ARCHIVE, enroll
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json")
ANGLE = pi / 24
SHOTS = 2**19
SEEDS = (902669, 902677)
TOL = 2e-11
ARMS = ("polar_forward", "polar_reverse", "azimuth_forward", "azimuth_reverse")
COMBINATIONS = np.array([comb(8, count) for count in range(9)])


def postings(minus):
    counts = np.arange(9)
    return COMBINATIONS * minus**counts * (1 - minus)**(8 - counts)


def posting_slope(minus):
    """Differentiate the eight-shot count law without dividing by its endpoints."""
    counts = np.arange(8)
    smaller = np.array([comb(7, count) for count in counts]) * minus**counts * (1 - minus)**(7 - counts)
    return 8 * (np.r_[0., smaller] - np.r_[smaller, 0.])


def neg_probability(donor, receiver):
    return float(np.clip((1 - (donor @ receiver)**2) / 2, 0, 1))


def source_controls(donor, receiver):
    overlap = donor @ receiver
    sine = np.sqrt(1 - overlap**2)
    assert sine > 1e-7
    toward = (receiver - overlap * donor) / sine
    sideways = np.cross(receiver, donor) / sine
    shifted = (donor - overlap * receiver) * cos(ANGLE) + overlap * receiver
    changes = [
        cos(ANGLE) * donor + sin(ANGLE) * toward,
        cos(ANGLE) * donor - sin(ANGLE) * toward,
        shifted + sin(ANGLE) * sine * sideways,
        shifted - sin(ANGLE) * sine * sideways,
    ]
    np.testing.assert_allclose(np.linalg.norm(changes, axis=1), 1, atol=TOL, rtol=0)
    np.testing.assert_allclose([toward @ sideways, receiver @ sideways, donor @ sideways], 0, atol=TOL, rtol=0)
    return changes, np.array([-overlap * sine, 0.])


def sample_joint(weight, analyzers, rng):
    # Each row retains the count selected by the eight original comparison slots
    # and both terminal outcomes from a separate receiver analyzer.
    laws = weight[:, None, None] * np.stack((1 - analyzers, analyzers), axis=2)
    counts = [rng.multinomial(SHOTS, law.ravel() / law.sum()).reshape(9, 2) for law in laws.transpose(1, 0, 2)]
    return np.asarray(counts)


def run():
    topology, source, cycle, _, sectors, _ = enroll()
    gateway = cycle[2]
    a, b, left_slot, _, p, q, active = topology["enrolled_links"][gateway]
    owners = topology["enrolled_owners"]
    assert active and sectors[2] == (1, 1)
    enrolled = [[owners[a]["row"], p], [owners[b]["row"], q]]
    assert enrolled == [[7961447, 10], [7961450, 8]]
    recorded_turns = np.array([sim.rotation(p, q, n)[3:, 3:] for n in range(9)])
    np.testing.assert_allclose(recorded_turns.imag, 0, atol=TOL, rtol=0)
    turns = recorded_turns.real
    starts = tuple(s - 1 for s in json.loads(held.DESIGN.read_text())["held_parked_sweeps"])
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    draws = sim.wide_draws(202)
    address = int(owners[a]["address"])
    tests = 320 * 2 * len(SEEDS) * (2 * len(ARMS) + len(COMBINATIONS))
    radius = sqrt(log(2 * tests / .01) / (2 * SHOTS))
    resolved, max_response = 0, np.zeros(2)
    answers = []

    def compare(**appointment):
        nonlocal resolved, max_response
        date = appointment["start"] + appointment["lag"]
        posted = int(appointment["native"][gateway])
        n = posted.bit_count()
        original_posted = appointment["native_material"][[a, b], [p, q]]
        donor, receiver = original_posted @ turns[n]
        np.testing.assert_allclose(np.linalg.norm([donor, receiver], axis=1), 1, atol=TOL, rtol=0)
        original_minus = neg_probability(donor, receiver)
        np.testing.assert_allclose(original_minus, appointment["probabilities"][gateway], atol=TOL, rtol=0)
        book_draws = draws(date - 1, sim.EXTERNAL, left_slot, (address,), 8)[0]
        (rebooked,) = np.packbits(book_draws < original_minus, bitorder="little")
        assert posted == rebooked

        outgoing = np.einsum("nij,j->ni", turns, receiver)
        density = np.einsum("ni,nj->nij", outgoing, outgoing)
        analyzers = np.column_stack((1 - density[:, 0, 0], density[:, 2, 2])).clip(0, 1)
        changes, source_slopes = source_controls(donor, receiver)
        variants = np.array([neg_probability(change, receiver) for change in changes])
        np.testing.assert_allclose(variants[2:], original_minus, atol=TOL, rtol=0)
        weights = np.array([postings(prob) for prob in variants])
        np.testing.assert_allclose(weights.sum(axis=1), 1, atol=TOL, rtol=0)
        laws = weights @ analyzers
        np.testing.assert_allclose(laws[2], laws[3], atol=TOL, rtol=0)

        # Change the launched donor in the product of the posted local turns
        # and retain its partner's output on each conditioned fresh copy.
        fixed_material = np.stack([np.stack((change, receiver)) @ turns[n].T for change in changes])
        np.testing.assert_array_equal(fixed_material[:, 1], np.repeat(fixed_material[:1, 1], len(ARMS), axis=0))
        np.testing.assert_allclose(fixed_material[0, 1], original_posted[1], atol=TOL, rtol=0)
        perturbation_bits = np.packbits(book_draws[None, :] < variants[:, None], bitorder="little", axis=1)[:, 0]
        assert perturbation_bits[2] == perturbation_bits[3] == posted

        # All receiver effects are linear reads of this outgoing matrix.
        density_slope = np.tensordot(posting_slope(original_minus), density, axes=1)
        jacobian = np.outer(density_slope.ravel(), source_slopes)
        np.testing.assert_array_equal(jacobian[:, 1], 0)
        exact = laws[0] - laws[1]
        banks = np.array([[sample_joint(w, analyzers, rng) for w in weights] for rng in rngs])
        frequencies = banks[..., 1].sum(axis=-1) / SHOTS
        np.testing.assert_allclose(frequencies, np.broadcast_to(laws, frequencies.shape), atol=radius, rtol=0)
        calibrations = np.array([rng.binomial(SHOTS, analyzers) for rng in rngs])
        offered_counts = np.array([[rng.multinomial(SHOTS, w / w.sum()) for w in weights] for rng in rngs])
        calibrated_rates = calibrations / SHOTS
        forecast = (offered_counts / SHOTS) @ calibrated_rates
        np.testing.assert_allclose(calibrated_rates, np.broadcast_to(analyzers, calibrated_rates.shape), atol=radius, rtol=0)
        np.testing.assert_allclose(forecast, np.broadcast_to(laws, forecast.shape), atol=2 * radius, rtol=0)
        np.testing.assert_allclose(forecast, frequencies, atol=3 * radius, rtol=0)
        contrasts = frequencies[:, 0] - frequencies[:, 1]
        significant = (contrasts[0] * contrasts[1] > 0) & np.all(abs(contrasts) > 2 * radius, axis=0)
        resolved += bool(significant[0])
        max_response = np.maximum(max_response, abs(exact))
        answers.append({
            "start_and_lag": [appointment["start"], appointment["lag"]],
            "original_and_intervened_bytes": [posted, *map(int, perturbation_bits)],
            "incoming_overlap_measure_minus_probability": round(original_minus, 12),
            "intervened_minus_probabilities": np.round(variants, 12).tolist(),
            "native_and_auxiliary_terminal_probabilities": np.round(laws, 12).tolist(),
            "fixed_word_terminal_probabilities_for_each_source": np.round(analyzers[n], 12).tolist(),
            "terminal_derivative_by_source_direction": np.round(np.outer(posting_slope(original_minus) @ analyzers, source_slopes), 12).tolist(),
            "independent_calibrated_terminal_hits_per_count": calibrations.tolist(),
            "independent_source_posting_counts": offered_counts.tolist(),
            "independent_forecast_by_bank_arm_and_analyzer": np.round(forecast, 12).tolist(),
            "two_bank_arm_analyzer_count_terminal_counts": banks.tolist(),
        })

    checked = replay.run(starts, record_booking=compare, topology=topology, source=source)
    assert len(answers) == 320 and resolved > 0
    return {
        "source_and_receiver": enrolled,
        "archive_range_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "archived_comparison_bits": checked["original_distinct_comparison_bits_checked"],
        "archived_terminal_bits": checked["original_terminal_bits_checked"],
        "intervention_angle_rad": ANGLE,
        "intervention_order": list(ARMS),
        "analyzer_order": ["native_not_first_basis_vector", "supplied_third_basis_vector"],
        "bank_seeds": list(SEEDS),
        "shots_per_setting": SHOTS,
        "simultaneous_99_percent_terminal_probability_halfwidth": radius,
        "held_appointments_resolved_in_native_detector_by_both_banks": resolved,
        "max_finite_polar_terminal_probability_changes": np.round(max_response, 12).tolist(),
        "appointments": answers,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = run()
    if args.write:
        OUT.write_text(json.dumps(receipt, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(OUT.read_bytes()), receipt)
    print("Native detector polar contrasts resolved on", receipt["held_appointments_resolved_in_native_detector_by_both_banks"],
          "held appointments. The azimuth contrast is exactly zero.")
