"""Compare a centre-phase detector with electric winding on the held X loop."""

import argparse
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...row_11.large_slice.lepton_search.persistent_x_loop.__main__ import (
    EDGES, PORTS, archive_panels, branch_instrument, graph_meters, lab, visit_permutations,
)


OUT = Path(__file__).with_name("receipt.json")
SHOTS = 2**19
SEEDS = (3_265_073, 3_265_079)
TOL = 3e-12
SETTINGS = ("real", "quadrature")


def followed_frames(incoming, visits, move):
    """Transport all three local references through the booked services."""
    frames = incoming.copy()
    marked = np.array([True, False, False])
    for seam, bank in visits:
        pair = (*lab.law.LABELLING, lab.PORTS)[seam]
        if move and pair in EDGES:
            left, right = map(PORTS.index, pair)
            frames[[left, right]] = frames[[right, left]]
            marked[[left, right]] = marked[[right, left]]
        posted = lab.sim.rotation(*pair, bank.bit_count()).real
        for port in pair:
            if port in PORTS:
                index = PORTS.index(port)
                start = 3 * int(marked[index])
                frames[index] = posted[start:start + 3, start:start + 3] @ frames[index]
    np.testing.assert_array_equal(marked, [True, False, False])
    np.testing.assert_allclose(frames @ frames.transpose(0, 2, 1),
                               np.broadcast_to(np.eye(3), frames.shape), atol=TOL)
    return frames


def aligned_reference(incoming, visits):
    parked = followed_frames(incoming, visits, False)
    returned = followed_frames(incoming, visits, True)
    alignment = parked @ returned.transpose(0, 2, 1)
    np.testing.assert_allclose(np.linalg.det(alignment), 1, atol=TOL)
    np.testing.assert_allclose(alignment @ returned, parked, atol=TOL)
    # Keep the returned X tag and both clear companions on the same
    # registered output in the two arms. Preserve the orthogonal Y control.
    read = parked[0, :, 0] @ (alignment[0] @ returned[0])
    np.testing.assert_allclose(read, [1, 0, 0], atol=TOL)
    return np.round(np.sum(parked[:, :, 0] * returned[:, :, 0], axis=1), 12).tolist()


def reference_counts(length, phase_index, shift, copied):
    """Evaluate both signed comparisons with a finite register and guard slots."""
    tape = np.exp(-2j * np.pi * phase_index * np.arange(length) / 3) / sqrt(length)
    np.testing.assert_allclose(abs(tape)**2, 1 / length, atol=TOL)
    parked = np.zeros(length + 2, dtype=complex)
    moved = parked.copy()
    parked[1:1 + length] = tape
    moved[1 + shift:1 + shift + length] = tape
    if copied:
        # The initial winding is independently copied to the column index.
        parked_words = np.zeros((length + 2, length), dtype=complex)
        moved_words = parked_words.copy()
        columns = np.arange(length)
        parked_words[1 + columns, columns] = tape
        moved_words[1 + shift + columns, columns] = tape
        parked, moved = parked_words.ravel(), moved_words.ravel()
    overlap = np.vdot(parked, moved)
    expected = (1 - abs(shift) / length) * np.exp(2j * np.pi * phase_index * shift / 3)
    np.testing.assert_allclose(overlap, 0 if copied and shift else expected, atol=TOL)
    readings = []
    for analyser in (1, 1j):
        probabilities = np.array([np.linalg.norm(parked + sign * analyser * moved)**2 / 4
                                  for sign in (1, -1)])
        np.testing.assert_allclose(probabilities.sum(), 1, atol=TOL)
        readings.append(probabilities / probabilities.sum())
    return np.array(readings)


def comparisons(direction):
    controls = {
        "sharp_initial_winding": (1, 1, direction, False),
        "three_winding_positive_reference": (3, 1, direction, False),
        "positive_reference": (27, 1, direction, False),
        "conjugate_reference": (27, -1, direction, False),
        "zero_phase_reference": (27, 0, direction, False),
        "copied_initial_winding": (27, 1, direction, True),
        "parked_or_ordinary": (27, 1, 0, False),
        "blank_without_drive": (27, 1, 0, False),
        "blank_with_supplied_closed_drive": (27, 1, direction, False),
    }
    return {name: reference_counts(*setting) for name, setting in controls.items()}


def run():
    panels, provenance = archive_panels()
    links, rhs, divergence = graph_meters()
    displacement = links.sum(axis=0)
    assert displacement.dot(displacement) == 3
    assert set(displacement) == {-1, 0, 1}
    permutations = visit_permutations()
    radius = sqrt(log(2 * len(panels) * len(comparisons(1)) * len(SEEDS) * len(SETTINGS) / .01) / (2 * SHOTS))
    dated = []
    for sweep, direction, incoming, visits in panels:
        aligned = aligned_reference(incoming, visits)
        word = [[seam, byte] for seam, byte in visits]
        charged = branch_instrument(incoming, visits, direction, "dressed", "x", permutations, rhs, divergence)
        orthogonal = branch_instrument(incoming, visits, direction, "dressed", "y", permutations, rhs, divergence)
        blank = branch_instrument(incoming, visits, direction, "dressed", "blank", permutations, rhs, divergence)
        ordinary = branch_instrument(incoming, visits, direction, "ordinary", "x", permutations, rhs, divergence)
        via = "return_with_oriented_face_displacement_and_original_x"
        assert charged[via] == 1 / 8 and orthogonal[via] == ordinary[via] == blank[via] == 0
        assert blank["return_with_oriented_face_displacement"] == 0
        assert max(charged["Gauss_mismatch_by_appointment"]) == 0
        assert ordinary["return_with_zero_link_displacement"] == 1

        probs = comparisons(direction)
        np.testing.assert_array_equal(probs["positive_reference"], probs["blank_with_supplied_closed_drive"])
        np.testing.assert_allclose(probs["positive_reference"][:, 0] + probs["conjugate_reference"][:, 0],
                                   [14 / 27, 1], atol=TOL)
        np.testing.assert_allclose(probs["copied_initial_winding"], 0.5, atol=TOL)
        np.testing.assert_allclose(probs["sharp_initial_winding"], 0.5, atol=TOL)
        banks = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, sweep])
            counts = {name: [rng.multinomial(SHOTS, row).tolist() for row in law]
                      for name, law in probs.items()}
            positive = counts["positive_reference"][1][0] / SHOTS
            negative = counts["conjugate_reference"][1][0] / SHOTS
            assert direction * (negative - positive) > .8 + 2 * radius
            banks.append(counts)
        dated.append({
            "sweep": sweep,
            "booked_services_and_bytes": word,
            "oriented_shift": direction,
            "parked_and_travel_material_overlaps_before_supplied_alignment": aligned,
            "ordinary_zero_displacement_return": ordinary["return_with_zero_link_displacement"],
            "independent_retained_comparison_original_X_and_winding": charged[via],
            "exact_bright_and_dark_laws": {name: np.round(law, 12).tolist() for name, law in probs.items()},
            "lab_bright_and_dark_counts": banks,
        })
    return {
        "archive": provenance,
        "measured_owner_row_and_start_port": [6_396_870, 8],
        "positive_loop_port_order": [*PORTS, PORTS[0]],
        "positive_winding_signed_seams": displacement.tolist(),
        "analysers": list(SETTINGS),
        "shots_per_analyser_per_bank": SHOTS,
        "bank_seeds": list(SEEDS),
        "simultaneous_99_probability_half_width": round(radius, 12),
        "dated_comparisons": dated,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = run()
    if args.write:
        OUT.write_text(json.dumps(record, indent=2) + "\n")
    elif record != json.loads(OUT.read_text()):
        raise SystemExit("Winding comparison differs from the saved observer receipt")
    print("Verified opposite centre quadratures, zero fringe with a copied winding, and a matching blank drive.")
