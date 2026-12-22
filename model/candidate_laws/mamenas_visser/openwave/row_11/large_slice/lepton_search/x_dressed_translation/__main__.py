"""Compare the one-link translation phase with the complete X return."""

import argparse
from itertools import product
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import cell

from .....row_20.comparison_green.instrument import lean_labels
from ..dressed_flux.__main__ import geometry
from ..electron_spin_charge import charge_readout
from ..persistent_x_loop.__main__ import (
    EDGES, PORTS, SHAPE, archive_panels, branch_instrument, graph_meters, initialize, lab,
    turn_axes, visit_permutations,
)
from ..x_passive_calorimetry.__main__ import carried, posted_clock


OUT = Path(__file__).with_name("receipt.json")
LEVELS = np.arange(-3, 4)
SEEDS = (6396917, 6396931)
STARTS = 2**20
TOL = 2e-11


def occupied_at(wave, address):
    """Read the destination mark while retaining all other indices."""
    indices = [slice(None)] * len(SHAPE)
    indices[address] = slice(3, 6)
    selected = np.zeros_like(wave)
    selected[tuple(indices)] = wave[tuple(indices)]
    return selected


def exchange(wave, address, orientation, permutations):
    edge = EDGES[(address + min(0, orientation)) % 3]
    return wave.ravel()[permutations[edge]].reshape(SHAPE)


def cut_preparation(incoming, visits, orientation, permutations):
    """Read the actual transported stocks in the fixed all-plus X return."""
    wave = initialize(incoming, "x")
    pairs = (*lab.law.LABELLING, lab.PORTS)
    for index, byte in visits:
        pair = pairs[index]
        if pair in EDGES:
            wave = (wave + wave.ravel()[permutations[pair]].reshape(SHAPE)) / 2
        else:
            wave = turn_axes(wave, pair, lab.sim.rotation(*pair, byte.bit_count()))
    end = 1 + orientation
    terminal = wave[3:, :3, :3, end, end, end]
    reference = carried(incoming, visits, (1, 1, 1))
    np.testing.assert_allclose(np.linalg.norm(terminal)**2, 1 / 64, atol=TOL, rtol=0)
    np.testing.assert_allclose(np.linalg.norm(np.tensordot(reference.conj(), terminal, axes=(0, 0)))**2,
                               1 / 64, atol=TOL, rtol=0)
    prepared = np.zeros_like(wave)
    # Independently reset the divergence-free return for the coherent
    # calibration. The returned material remains the comparison stock.
    prepared[3:, :3, :3, 1, 1, 1] = 8 * terminal
    return prepared, reference


def marked_words(prepared, permutations, moves):
    """Use the same two clear stocks and the same original X at every word."""
    words = {0: prepared}
    for direction in (1, -1):
        for old in range(0, 3 * direction, direction):
            words[old + direction] = exchange(words[old], old % 3, direction, permutations)
    ordered = np.stack([words[int(index)] for index in LEVELS])
    flat = ordered.reshape(len(ordered), -1)
    np.testing.assert_allclose(flat.conj() @ flat.T, np.eye(len(ordered)), atol=TOL, rtol=0)
    for index, wave in zip(LEVELS, ordered, strict=True):
        winding, address = divmod(index, 3)
        link_levels = winding + (np.arange(3) < address)
        # Every amplitude belongs to the same charged port and three sharp
        # links. The incidence check reads load changes independently.
        np.testing.assert_allclose(wave, occupied_at(wave, address), atol=TOL, rtol=0)
        link_law = (abs(wave)**2).sum(axis=(0, 1, 2))
        expected = np.zeros((3, 3, 3))
        expected[tuple(link_levels + 1)] = 1
        np.testing.assert_allclose(link_law, expected, atol=TOL, rtol=0)
        np.testing.assert_array_equal(moves @ link_levels, np.eye(12, dtype=int)[PORTS[address]]
                                      - np.eye(12, dtype=int)[PORTS[0]])
    return ordered


def step_reader(words, orientation, permutations, bare=False):
    """Contract each directed edge read with the admitted Gauss words."""
    columns = []
    flat = words.reshape(len(words), -1)
    for index, wave in zip(LEVELS, words, strict=True):
        address = index % 3
        target = (address + orientation) % 3
        moved = (wave.swapaxes(address, target) if bare
                 else exchange(wave, address, orientation, permutations))
        columns.append(flat.conj() @ occupied_at(moved, target).ravel())
    matrix = np.stack(columns, axis=1)
    expected = np.zeros(matrix.shape)
    if not bare:
        expected = np.diag(np.ones(len(words) - 1), k=-orientation)
    np.testing.assert_allclose(matrix, expected, atol=TOL, rtol=0)
    return matrix


def compare(preparation, reader, phase):
    """Two signed outputs and the refusal of the prepared shift."""
    if preparation.ndim == 1:
        shifted = reader @ preparation
        offered = np.array([np.linalg.norm(preparation + sign * phase * shifted)**2 / 4
                            for sign in (1, -1)])
    else:
        outputs = [(np.eye(len(reader)) + sign * phase * reader) / 2 for sign in (1, -1)]
        offered = np.array([np.trace(output @ preparation @ output.conj().T).real for output in outputs])
    return np.r_[offered, max(0, 1 - offered.sum())]


def encode_comparison(preparation, reader, rngs, error):
    laws = [compare(preparation, reader, phase) for phase in (1, -1j)]
    recorded = [[rng.multinomial(STARTS, law / law.sum()).tolist() for law in laws] for rng in rngs]
    expected = [float(law[0] - law[1]) for law in laws]
    signed = [[(plus - minus) / STARTS for plus, minus, _ in bank] for bank in recorded]
    np.testing.assert_allclose(signed, np.broadcast_to(expected, (len(SEEDS), 2)), atol=error, rtol=0)
    return {"exact_plus_minus_refused_laws": np.round(laws, 12).tolist(), "two_count_banks": recorded,
            "signed_quadratures": np.round(signed, 12).tolist()}


def panel(day, orientation, incoming, visits, permutations, rhs, divergence, moves, error):
    prepared, returned_x = cut_preparation(incoming, visits, orientation, permutations)
    words = marked_words(prepared, permutations, moves)
    first = step_reader(words, orientation, permutations)
    third = np.linalg.matrix_power(first, 3)
    bare = step_reader(words, orientation, permutations, bare=True)
    home = np.eye(len(words))[3]
    np.testing.assert_allclose(third @ home, np.eye(len(words))[3 + 3 * orientation], atol=TOL)

    aperture = "return_with_oriented_face_displacement_and_original_x"
    pinned = {}
    for arm, mode, stock in (("ordinary", "ordinary", "x"), ("retained", "dressed", "x"),
                             ("stopped", "stopped", "x"), ("orthogonal", "dressed", "y")):
        readout = branch_instrument(incoming, visits, orientation, mode, stock, permutations, rhs, divergence)
        assert max(readout["Gauss_mismatch_by_appointment"]) == 0
        assert readout[aperture] == (1 / 8 if arm == "retained" else 0)
        pinned[arm] = readout[aperture]

    angles = np.array([pi / 6, 5 * pi / 6])
    wave_packets = np.exp(-1j * angles[:, None] * LEVELS) / sqrt(len(words))
    diagonal = abs(wave_packets)**2
    np.testing.assert_allclose(diagonal, 1 / len(words), atol=TOL, rtol=0)
    coherent_fields = wave_packets @ words.reshape(len(words), -1)
    np.testing.assert_allclose(abs(coherent_fields[0])**2, abs(coherent_fields[1])**2, atol=TOL, rtol=0)
    # Every codeword carries the same marked orbital, even when its port changes.
    # Apply the independently defined marked-sector eigenline analyzer in the
    # transported source frame before comparing the resulting count law.
    _, _, axis, gap = posted_clock(visits)
    ruler = abs(axis.conj().T @ returned_x)**2
    np.testing.assert_allclose(ruler @ np.arange(3), 1, atol=TOL, rtol=0)
    local_energy_laws = diagonal @ np.broadcast_to(ruler, (len(words), len(ruler)))
    np.testing.assert_allclose(local_energy_laws[0], local_energy_laws[1], atol=TOL, rtol=0)
    rngs = [np.random.default_rng([seed, day]) for seed in SEEDS]
    exact_first = np.array([np.vdot(state, first @ state) for state in wave_packets])
    exact_third = np.array([np.vdot(state, third @ state) for state in wave_packets])
    np.testing.assert_allclose(exact_first, (6 / 7) * np.exp(1j * orientation * angles), atol=TOL, rtol=0)
    np.testing.assert_allclose(exact_third, (4 / 7) * np.exp(3j * orientation * angles), atol=TOL, rtol=0)
    np.testing.assert_allclose(exact_third[0], exact_third[1], atol=TOL, rtol=0)
    assert abs(exact_first[0].real - exact_first[1].real) > 1.48
    measured = {}
    for name, state, reader in (
        ("first_phase_one_step", wave_packets[0], first),
        ("alias_phase_one_step", wave_packets[1], first),
        ("first_phase_full_return", wave_packets[0], third),
        ("alias_phase_full_return", wave_packets[1], third),
        ("copied_charge_and_link", np.diag(diagonal[0]), first),
        ("bare_shift", wave_packets[0], bare),
        ("parked_same_stock", home, np.eye(len(words))),
        ("sharp_x_complete_return", home, third),
    ):
        measured[name] = encode_comparison(state, reader, rngs, error)
    for first_bank, alias_bank in zip(measured["first_phase_one_step"]["signed_quadratures"],
                                      measured["alias_phase_one_step"]["signed_quadratures"], strict=True):
        assert first_bank[0] - error > .73 and alias_bank[0] + error < -.73
    return {
        "sweep": day, "orientation": orientation,
        "booked_triangle_bytes": [byte for index, byte in visits if index < 30 and lab.law.LABELLING[index] in EDGES],
        "original_x_and_winding_gate_probabilities": pinned,
        "fixed_plus_plus_plus_x_selection_probability": 1 / 64,
        "same_local_rung_law": np.round(local_energy_laws[0], 12).tolist(),
        "local_gap_radians_per_booked_service": round(gap, 12),
        "measured": measured,
    }


def electric_ledger(links, moves):
    """Meter the electric energy of every sharp word above one initial reference."""
    boundary, _, _ = geometry(lean_labels(cell()))
    source_load = np.eye(12)[PORTS[0]] - 1 / 12
    electric = boundary.T @ np.linalg.solve(boundary @ boundary.T + np.ones((12, 12)) / 12, source_load)
    np.testing.assert_array_equal(boundary @ links.T, moves)
    energies = []
    loaded = np.eye(12, dtype=int)[list(PORTS)] - np.eye(12, dtype=int)[PORTS[0]]
    admitted = {
        (address, levels) for address, need in enumerate(loaded)
        for levels in product((-1, 0, 1), repeat=3)
        if np.array_equal(moves @ np.array(levels), need)
    }
    assert len(admitted) == len(LEVELS)
    for index in LEVELS:
        winding, address = divmod(index, 3)
        levels = winding + (np.arange(3) < address)
        assert (address, tuple(levels)) in admitted
        full_field = electric + levels @ links
        np.testing.assert_allclose(boundary @ full_field, np.eye(12)[PORTS[address]] - 1 / 12, atol=TOL)
        energies.append(float((full_field @ full_field - electric @ electric) / 2))
    np.testing.assert_allclose(energies, [1.5, 49 / 60, 19 / 60, 0, 19 / 60, 49 / 60, 1.5], atol=TOL, rtol=0)
    return {"electric_energy_over_initial_reference_by_word": np.round(energies, 12).tolist(),
            "probability_per_word_in_either_phase_control": 1 / len(energies)}


def run():
    panels, archive = archive_panels()
    charge = charge_readout(panels[1][2][0, :, 0])
    assert charge["source_minus_clear_reference_coulomb_units"] == 1
    links, rhs, divergence = graph_meters()
    moves = np.column_stack([np.eye(12, dtype=int)[end] - np.eye(12, dtype=int)[start]
                             for start, end in zip(PORTS, (*PORTS[1:], PORTS[0]), strict=True)])
    permutations = visit_permutations()
    error = sqrt(2 * log(2 * len(panels) * len(SEEDS) * 8 * 2 / .01) / STARTS)
    return {"archive": archive, "triangle_ports": PORTS, "signed_register_words": LEVELS.tolist(),
            "phase_controls_in_sixth_pi_units": [1, 5],
            "rail_amplitude": "1/sqrt(7)", "start_count_by_setting_and_bank": STARTS,
            "electric_ledger": electric_ledger(links, moves),
            "seeds": SEEDS, "simultaneous_99_signed_margin": round(error, 12),
            "sweeps": [panel(*book, permutations, rhs, divergence, moves, error) for book in panels]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(record)
    elif json.loads(record) != json.loads(OUT.read_text()):
        raise SystemExit("X translation comparisons differ from the saved receipt")
    print("Verified the signed translation alias, the returned X tag and the independent one-step comparison.")
