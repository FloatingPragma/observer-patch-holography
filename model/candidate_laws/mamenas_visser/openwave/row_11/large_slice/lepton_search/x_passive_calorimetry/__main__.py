"""Compare the returned 10M X mark with a separately clocked cold receiver."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from .....observer_atlas.smart_batch.records import counts, radius
from ..direct_x_arrival import clean, signed_generator
from ..persistent_x_loop.__main__ import archive_panels, branch_instrument, graph_meters, lab, visit_permutations
from ..x_loop_work.__main__ import itinerary


RECEIPT = Path(__file__).with_name("receipt.json")
EDGE = (8, 9)
SEEDS = (869093, 869119)
STARTS = 2**22
CLOCK_OFFERS = 2**20
CLOCK_EXPOSURE = 4
TOL = 2e-11
RUNGS = np.arange(3)
WORDS = tuple(product((1, -1), repeat=3))


def posted_clock(visits):
    seam = lab.law.LABELLING.index(EDGE)
    byte = dict(visits)[seam]
    turn = lab.sim.rotation(*EDGE, byte.bit_count())
    values, basis = signed_generator(
        {"source": EDGE[0], "clear_receiver": EDGE[1], "posted_negatives": byte.bit_count()}, turn
    )
    gap = float(values[2])
    assert gap > 0
    np.testing.assert_allclose(values, [-gap, 0, gap], atol=TOL)
    np.testing.assert_allclose(basis[:, 1].imag, 0, atol=TOL)
    basis[:, 2] = basis[:, 0].conj()
    return byte, turn[3:, 3:], basis, gap


def clock_read(rng, clock):
    _, turn, basis, gap = clock
    comparison = basis.conj().T @ np.linalg.matrix_power(turn, CLOCK_EXPOSURE) @ basis
    np.testing.assert_allclose(comparison, np.diag(comparison.diagonal()), atol=TOL)
    phase = comparison.diagonal()[1:] * comparison.diagonal()[:-1].conj()
    probabilities = (1 + np.column_stack((phase.real, phase.imag))) / 2
    numbers = rng.binomial(CLOCK_OFFERS, np.round(probabilities.clip(0, 1), 13))
    dials = 2 * numbers / CLOCK_OFFERS - 1
    measured_gaps = np.arctan2(dials[:, 1], dials[:, 0]) / CLOCK_EXPOSURE
    bound = np.arcsin(2 * np.sqrt(2) * radius(CLOCK_OFFERS) / np.linalg.norm(dials, axis=1)) / CLOCK_EXPOSURE
    assert np.all(abs(measured_gaps - gap) <= bound)
    return {
        "plus_counts_cosine_and_sine": numbers.tolist(),
        "measured_gap": float(measured_gaps.mean()),
        "gap_radius": float(bound.mean()),
    }


def carried(incoming, visits, word):
    """Apply every posted rotation that reaches the enrolled moving orbital."""
    _, turns = itinerary(visits, word)
    source = incoming[0, :, 0].copy()
    for turn in turns:
        source = turn @ source
    np.testing.assert_allclose(np.linalg.norm(source), 1, atol=TOL)
    return source


def terminal_law(source, basis, turn, retained):
    """Rung probabilities at the donor and receiver after the terminal contact."""
    pair = np.outer(source, basis[:, 0])
    if retained:
        retained_amplitudes = ((pair + pair.T) / 2, turn @ ((pair - pair.T) / 2) @ turn.T)
        output = (*retained_amplitudes, np.zeros((3, 3), dtype=complex))
    else:
        output = (np.zeros((3, 3), dtype=complex), np.zeros((3, 3), dtype=complex), turn @ pair @ turn.T)
    return np.array([abs(basis.conj().T @ branch @ basis.conj()) ** 2 for branch in output])


def draw_joint(rng, records):
    refused = max(0, 1 - float(records.sum()))
    result = counts(rng, np.r_[records.ravel(), refused], STARTS)
    return result[:-1].reshape(records.shape), int(result[-1])


def response_law(arms, basis, turn, retained):
    terminal, direct = [], []
    for _, probability, source in arms:
        read = abs(basis.conj().T @ source) ** 2
        joint = terminal_law(source, basis, turn, retained)
        total = joint.sum(axis=0)
        np.testing.assert_allclose(
            np.bincount((RUNGS[:, None] + RUNGS[None, :]).ravel(), weights=total.ravel(), minlength=5),
            np.r_[read, 0, 0], atol=TOL,
        )
        terminal.append(probability * joint)
        direct.append(probability * read)
    return np.asarray(direct), np.asarray(terminal)


def read_arm(rng, direct, terminal, donor, receiver):
    cuts, refused_cuts = draw_joint(rng, direct)
    after, refused_after = draw_joint(rng, terminal)
    before_mean = float(np.sum(cuts * RUNGS) / cuts.sum())
    remaining_mean = float(np.sum(after * RUNGS[:, None]) / after.sum())
    stored_mean = float(np.sum(after * RUNGS[None, :]) / after.sum())
    before_error, after_error = radius(int(cuts.sum()), 2), radius(int(after.sum()), 2)
    gap_d, gap_r = donor["measured_gap"], receiver["measured_gap"]
    gap_d_error, gap_r_error = donor["gap_radius"], receiver["gap_radius"]
    total_change = (remaining_mean - before_mean) * gap_d + stored_mean * gap_r
    error = (before_error + after_error) * gap_d + after_error * gap_r + 2 * (gap_d_error + gap_r_error)
    flat_terminal = after.reshape(len(after), -1)
    sparse = [
        [[int(i), int(row[i])] for i in np.flatnonzero(row)]
        for row in flat_terminal
    ]
    return {
        "gate_then_initial_rung_counts_by_route_word": cuts.tolist(),
        "initial_rung_gate_refusals": refused_cuts,
        "nonzero_terminal_bins_by_route_word": sparse,
        "terminal_gate_refusals": refused_after,
        "qualified_means_in_rungs": {
            "before": before_mean, "remaining": remaining_mean, "receiver_gain": stored_mean,
        },
        "simultaneous_99_initial_and_terminal_rung_mean_radii": [before_error, after_error],
        "two_clock_energy_change": total_change,
        "simultaneous_99_energy_change_radius": error,
    }


def panel(panel_id, panels, clocks, permutations, rhs, divergence):
    day, direction, incoming, visits = panels[panel_id]
    byte, turn, basis, gap = clocks[panel_id]
    other_id = 1 if panel_id != 1 else 0
    other_day = panels[other_id][0]
    other_byte, other_turn, other_basis, other_gap = clocks[other_id]
    assert abs(gap - other_gap) > 0.04
    # Install the different booked frequency in the same resolved receiver
    # lines. The supplied alignment changes the reference, not the joint readout.
    alignment = basis @ other_basis.conj().T
    np.testing.assert_allclose(alignment.imag, 0, atol=TOL)
    detuned_clock = other_byte, alignment @ other_turn @ alignment.conj().T, basis, other_gap
    route = branch_instrument(incoming, visits, direction, "dressed", "x", permutations, rhs, divergence)
    y_route = branch_instrument(incoming, visits, direction, "dressed", "y", permutations, rhs, divergence)
    ordinary_route = branch_instrument(incoming, visits, direction, "ordinary", "x", permutations, rhs, divergence)
    aperture = "return_with_oriented_face_displacement_and_original_x"
    assert route[aperture] == 1 / 8 and y_route[aperture] == ordinary_route[aperture] == 0
    tagged = []
    for word, total, original in route["whole_parity_word_face_and_x_reads"]:
        assert total == original == 1 / 64
        tagged.append((word, original, carried(incoming, visits, word)))
    assert [tuple(arm[0]) for arm in tagged] == list(WORDS)
    parked = [((), 1, carried(incoming, visits, ()))]
    references = {
        "cold_mark": [((), 1, basis[:, 0])],
        "upper_mark": [((), 1, basis[:, 2])],
    }
    laws = {
        "returned": response_law(tagged, basis, turn, True),
        "parked": response_law(parked, basis, turn, True),
        "ordinary_terminal": response_law(tagged, basis, turn, False),
        **{name: response_law(arm, basis, turn, True) for name, arm in references.items()},
    }
    for arm in (*tagged, *parked):
        source = arm[2]
        weights = abs(basis.conj().T @ source) ** 2
        np.testing.assert_allclose(weights[0], weights[2], atol=TOL)
        np.testing.assert_allclose(weights @ RUNGS, 1, atol=TOL)
    for rung in RUNGS:
        for retained in (False, True):
            joint = terminal_law(basis[:, rung], basis, turn, retained)
            allowed = RUNGS[:, None] + RUNGS[None, :] == rung
            assert joint[:, ~allowed].sum() < TOL
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, day])
        donor = clock_read(rng, clocks[panel_id])
        receiver = clock_read(rng, clocks[panel_id])
        detuned_receiver = clock_read(rng, detuned_clock)
        result = {name: read_arm(rng, *law, donor, receiver) for name, law in laws.items()}
        result["detuned_receiver"] = read_arm(rng, *laws["returned"], donor, detuned_receiver)
        for name, expected in (
            ("returned", (1, 0.5, 0.5)), ("parked", (1, 0.5, 0.5)), ("ordinary_terminal", (1, 1, 0)),
            ("cold_mark", (0, 0, 0)), ("upper_mark", (2, 1, 1)), ("detuned_receiver", (1, 0.5, 0.5)),
        ):
            read = result[name]
            before_error, after_error = read["simultaneous_99_initial_and_terminal_rung_mean_radii"]
            means = read["qualified_means_in_rungs"].values()
            assert all(abs(x - target) <= error for x, target, error in
                       zip(means, expected, (before_error, after_error, after_error), strict=True))
            discrepancy = 0 if name != "detuned_receiver" else (detuned_clock[3] - gap) / 2
            assert abs(read["two_clock_energy_change"] - discrepancy) <= read["simultaneous_99_energy_change_radius"]
            if name == "detuned_receiver":
                assert abs(read["two_clock_energy_change"]) > read["simultaneous_99_energy_change_radius"]
        return_read, park_read = result["returned"], result["parked"]
        difference = (return_read["qualified_means_in_rungs"]["receiver_gain"] -
                      park_read["qualified_means_in_rungs"]["receiver_gain"])
        difference_radius = sum(row["simultaneous_99_initial_and_terminal_rung_mean_radii"][1]
                                for row in (return_read, park_read))
        assert abs(difference) <= difference_radius
        labs.append({
            "donor_clock": donor, "receiver_clock": receiver, "detuned_receiver_clock": detuned_receiver,
            "arms": result, "returned_minus_parked_receiver_gain": difference,
            "simultaneous_99_returned_minus_parked_radius": difference_radius,
        })
    return {
        "sweep": day, "face_orientation": direction,
        "extracted_8_9_bank_hex": f"{byte:02x}", "same_seam_detuned_sweep": other_day,
        "reference_gap_radians_per_service": gap,
        "reference_original_X_apertures": {
            "retained": route[aperture], "ordinary": ordinary_route[aperture], "Y": y_route[aperture],
        },
        "banks": labs,
    }


def run():
    panels, archive = archive_panels()
    clocks = [posted_clock(visits) for _, _, _, visits in panels]
    _, rhs, divergence = graph_meters()
    permutations = visit_permutations()
    return {
        "source_owner_row_and_port": [lab.ROWS[0], EDGE[0]],
        "archive": archive,
        "clock_seam": list(EDGE),
        "original_starts_per_bank_and_read": STARTS,
        "clock_offers_per_pair_and_quadrature": CLOCK_OFFERS,
        "clock_reference_services_per_offer": CLOCK_EXPOSURE,
        "seeds": list(SEEDS),
        "complete_route_parity_words": WORDS,
        "terminal_sign_order": ["plus", "minus", "ordinary_posted"],
        "terminal_bin_shape_per_route_word": [3, 3, 3],
        "sweeps": [panel(i, panels, clocks, permutations, rhs, divergence) for i in range(len(panels))],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    payload = json.dumps(clean(run()), allow_nan=False, indent=2) + "\n"
    if options.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise SystemExit("Passive X calorimetry differs from the saved receipt")
    print("Verified the original X aperture, matched cold stock and detuned work control.")
