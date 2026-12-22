"""Compare an independently clocked probe and its store on held X arrivals."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm

from .....observer_atlas.smart_batch.records import counts, radius
from ...mass_calibration_leptons.bridge_work import COLD_STORE, LEVELS as STORE_LEVELS, store_lift
from ..persistent_x_loop.__main__ import (
    PORTS, archive_panels, graph_meters, lab, turn_axes, visit_permutations,
)
from ..x_dressed_translation.__main__ import (
    LEVELS, compare, cut_preparation, electric_ledger, exchange, marked_words, occupied_at, step_reader,
)
from ..x_kinetic_range.__main__ import APERTURE, plain
from ..x_passive_calorimetry.__main__ import CLOCK_OFFERS, clock_read, posted_clock


OUT = Path(__file__).with_name("receipt.json")
SEEDS = (111109, 111127)
STARTS = 2**27
TOL = 2e-11
PROBE_BINS = np.arange(-1, 2)
PROBE_COLD = 1
PROBE_SITES = np.arange(3)
FOURIER = np.exp(2j * np.pi * np.outer(PROBE_SITES, PROBE_BINS) / 3) / np.sqrt(3)
HOLD = (8, 9)
PROBE_CLOCK = (6, 10)


def booked_turn(pair, visits):
    byte = dict(visits)[lab.law.LABELLING.index(pair)]
    negatives = byte.bit_count()
    rotation = lab.sim.rotation(*pair, negatives)
    coupling, potential = lab.law.cell_seam_terms(pair)
    scale = np.sqrt(min(2.0, 4 * negatives / lab.sim.SHOTS))
    phase = lab.law.THETA * (1j * scale * coupling + scale**2 * potential)
    np.testing.assert_allclose(expm(1j * phase), rotation, atol=TOL, rtol=0)
    np.testing.assert_allclose(rotation[:3, 3:], 0, atol=TOL, rtol=0)
    np.testing.assert_allclose(rotation[3:, :3], 0, atol=TOL, rtol=0)
    return byte, rotation, phase


def clear_probe_clock(visits):
    byte, rotation, phase = booked_turn(PROBE_CLOCK, visits)
    values, basis = np.linalg.eigh(phase[:3, :3])
    gap = float(values[2])
    assert 0 < gap < np.pi / 2
    np.testing.assert_allclose(values, [-gap, 0, gap], atol=TOL, rtol=0)
    return byte, rotation[:3, :3], basis, gap


def probe_clock_read(rng, clock):
    """Time the independently booked clear probe through two full turns."""
    _, turn, basis, gap = clock
    phase = np.diag(basis.conj().T @ (turn @ turn) @ basis)
    adjacent = phase[1:] * phase[:-1].conj()
    probabilities = (1 + np.column_stack((adjacent.real, adjacent.imag))) / 2
    plus = rng.binomial(CLOCK_OFFERS, np.round(probabilities.clip(0, 1), 13))
    dials = 2 * plus / CLOCK_OFFERS - 1
    gaps = np.arctan2(dials[:, 1], dials[:, 0]) / 2
    error = np.arcsin(2 * np.sqrt(2) * radius(CLOCK_OFFERS) / np.linalg.norm(dials, axis=1)) / 2
    np.testing.assert_array_less(abs(gaps - gap), error)
    return {"plus_counts_cosine_and_sine": plus.tolist(), "measured_gap": float(gaps.mean()),
            "gap_radius": float(error.mean())}


def meter_hold(hold, phase):
    """Read each sector's rung change without reading either endpoint sector."""
    basis = block_diag(*(np.linalg.eigh(phase[s:s+3, s:s+3])[1] for s in (0, 3)))
    dial = basis.conj().T @ hold @ basis
    pointer = np.eye(STORE_LEVELS)
    # First write the negative initial line number to the pointer. The
    # second comparison adds the final line on the same pointer.
    before = block_diag(*(np.roll(pointer, -line, axis=0) for line in (*range(3), *range(3))))
    operation = np.kron(dial, pointer)
    metered = before.conj().T @ operation @ before
    np.testing.assert_allclose(metered, operation, atol=TOL, rtol=0)


def probe_columns(active):
    """Resolve the probe's Fourier bin and store rung independently."""
    columns = []
    for level in LEVELS:
        plate = np.eye(3)
        if active:
            plate[level % 3, level % 3] = -1
        contact = FOURIER.conj().T @ plate @ FOURIER
        paid = store_lift(contact)
        output = paid[:, PROBE_COLD * STORE_LEVELS + COLD_STORE].reshape(3, STORE_LEVELS)
        expected = np.zeros((3, STORE_LEVELS), dtype=complex)
        for i, q in enumerate(PROBE_BINS):
            expected[i, COLD_STORE - q] = contact[i, PROBE_COLD]
        np.testing.assert_allclose(output, expected, atol=TOL, rtol=0)
        columns.append(output)
    return np.asarray(columns)


def fixed_reader(words, permutations):
    """Contract the same dressed exchange against the actual final X tags."""
    flat = words.reshape(len(words), -1)
    columns = []
    for level, word in zip(LEVELS, words, strict=True):
        address = level % len(PORTS)
        moved = exchange(word, address, 1, permutations)
        accepted = occupied_at(moved, (address + 1) % len(PORTS))
        columns.append(flat.conj() @ accepted.ravel())
    matrix = np.stack(columns, axis=1)
    np.testing.assert_allclose(matrix.imag, 0, atol=TOL, rtol=0)
    np.testing.assert_allclose(matrix, np.diag(np.diag(matrix, -1), -1), atol=TOL, rtol=0)
    return matrix


def outcome_laws(columns, reader, dephase=False):
    """Keep the probe, its store and the terminal X phase in the same record."""
    labs = np.zeros((2, 3, STORE_LEVELS, 3))
    quadratures = {}
    for i, q in enumerate(PROBE_BINS):
        stock = columns[:, i, COLD_STORE - q] / np.sqrt(len(LEVELS))
        mass = float(np.vdot(stock, stock).real)
        if mass <= TOL:
            continue
        material = stock / np.sqrt(mass)
        rho = np.diag(abs(material)**2) if dephase else material
        labs[:, i, COLD_STORE - q] = mass * np.array([compare(rho, reader, p) for p in (1, -1j)])
        quadratures[str(q)] = (labs[:, i, COLD_STORE - q, 0] - labs[:, i, COLD_STORE - q, 1]) / mass
    np.testing.assert_allclose(labs.sum(axis=(1, 2, 3)), 1, atol=TOL, rtol=0)
    return labs, quadratures


def prepared_laws(prepared, visits, permutations, moves, field):
    byte, hold, held_phase = booked_turn(HOLD, visits)
    meter_hold(hold, held_phase)
    words = marked_words(prepared, permutations, moves)
    initial_reader = step_reader(words, 1, permutations)
    transported = np.stack([turn_axes(word, HOLD, hold) for word in words])
    np.testing.assert_allclose(fixed_reader(words, permutations), initial_reader, atol=TOL, rtol=0)
    held_reader = fixed_reader(transported, permutations)
    for level, word in zip(LEVELS, transported, strict=True):
        winding, address = divmod(int(level), len(PORTS))
        np.testing.assert_allclose(word, occupied_at(word, address), atol=TOL, rtol=0)
        occupied_links = winding + (np.arange(3) < address) + 1
        np.testing.assert_allclose(np.linalg.norm(word[:, :, :, *occupied_links]), 1, atol=TOL, rtol=0)
    active, parked = probe_columns(True), probe_columns(False)
    masses = abs(active)**2
    np.testing.assert_allclose(masses.sum(axis=2), np.tile([4 / 9, 1 / 9, 4 / 9], (len(words), 1)), atol=TOL)
    # Reading the address and the three signed links gives the same field
    # spectrum before and after the diagonal kick, including by probe bin.
    field_means = (field[:, None] * masses.sum(axis=2)).sum(axis=0) / masses.sum(axis=(0, 2))
    np.testing.assert_allclose(field_means, field.mean(), atol=TOL, rtol=0)
    settings = (
        ("probe_and_parked_X", active, initial_reader, False),
        ("probe_and_held_X", active, held_reader, False),
        ("probe_parked_and_held_X", parked, held_reader, False),
        ("sharp_word_read_before_interference", active, held_reader, True),
    )
    laws, reads = {}, {}
    for name, columns, reader, dephased in settings:
        laws[name], reads[name] = outcome_laws(columns, reader, dephased)
    idle, held = (reads[name] for name in ("probe_and_parked_X", "probe_and_held_X"))
    for table in (idle, held):
        standing = table["0"][0]
        assert standing > 0.25
        for q in PROBE_BINS:
            signed = np.exp(2j * np.pi * q / 3) * standing
            np.testing.assert_allclose(table[str(q)], [signed.real, signed.imag], atol=TOL, rtol=0)
    np.testing.assert_allclose(list(reads["sharp_word_read_before_interference"].values()), 0, atol=TOL)
    return laws, reads, byte, float(field.mean())


def sampled_record(rng, law, exact):
    banks = [counts(rng, np.r_[APERTURE * quadrature.ravel(), 1 - APERTURE], STARTS) for quadrature in law]
    responses = [bank[:-1].reshape(law.shape[1:]) for bank in banks]
    clock_words = {}
    for q, values in exact.items():
        i = int(q) + 1
        counts_at_probe = [bank[i, COLD_STORE - int(q)] for bank in responses]
        totals = [int(row.sum()) for row in counts_at_probe]
        observed = [(int(row[0]) - int(row[1])) / total for row, total in zip(counts_at_probe, totals, strict=True)]
        errors = [radius(total, width=2) for total in totals]
        np.testing.assert_array_less(abs(np.array(observed) - values), errors)
        clock_words[q] = {"quadratures": observed, "radii": errors}
    return {
        "counts_by_quadrature_probe_store_and_X_phase": [row.tolist() for row in responses],
        "preparation_refusals": [int(bank[-1]) for bank in banks],
        "terminal_quadratures_by_probe_bin": clock_words,
    }


def phase_difference(held, parked):
    """Measure the extra phase and bound it using both quadrature banks."""
    def polar(record):
        real, imaginary = record["quadratures"]
        error = np.linalg.norm(record["radii"]) / np.hypot(real, imaginary)
        assert 0 < error < 1
        return np.arctan2(imaginary, real), np.arcsin(error)

    held_angle, held_error = polar(held)
    parked_angle, parked_error = polar(parked)
    delta = float(np.angle(np.exp(1j * (held_angle - parked_angle))))
    bound = float(held_error + parked_error)
    assert abs(delta) <= bound
    return {"radians": delta, "radius": bound}


def run_panel(day, orientation, incoming, visits, permutations, moves, field):
    prepared, _ = cut_preparation(incoming, visits, orientation, permutations)
    laws, reads, byte, field_mean = prepared_laws(prepared, visits, permutations, moves, field)
    probe, donor = clear_probe_clock(visits), posted_clock(visits)
    banks = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, day])
        probe_read, donor_read = probe_clock_read(rng, probe), clock_read(rng, donor)
        records = {name: sampled_record(rng, law, reads[name]) for name, law in laws.items()}
        native_pointer = {}
        for name in ("probe_and_held_X", "probe_parked_and_held_X", "sharp_word_read_before_interference"):
            native_pointer[name] = [[STARTS - refused, 0] for refused in records[name]["preparation_refusals"]]
        held = records["probe_and_held_X"]["terminal_quadratures_by_probe_bin"]
        parked = records["probe_and_parked_X"]["terminal_quadratures_by_probe_bin"]
        for q in (-1, 1):
            assert q * held[str(q)]["quadratures"][1] > held[str(q)]["radii"][1]
        banks.append({
            "probe_clock": probe_read, "X_clock": donor_read, "terminal_records": records,
            "native_pointer_zero_and_nonzero_per_quadrature": native_pointer,
            "held_minus_parked_phase": {q: phase_difference(held[q], parked[q]) for q in held},
        })
    return {"sweep": day, "held_byte": f"{byte:02x}", "probe_clock_byte": f"{probe[0]:02x}",
            "exact_probe_gap_radians_per_service": probe[-1], "X_hold_phase_work_in_local_rungs": 0,
            "field_energy_by_probe_bin": [field_mean] * 3, "exact_terminal_quadratures": reads, "banks": banks}


def run():
    panels, archive = archive_panels()
    permutations = visit_permutations()
    links, _, _ = graph_meters()
    eye = np.eye(12, dtype=int)
    moves = np.column_stack([eye[end] - eye[start]
                             for start, end in zip(PORTS, (*PORTS[1:], PORTS[0]), strict=True)])
    field = np.array(electric_ledger(links, moves)["electric_energy_over_initial_reference_by_word"])
    return plain({"archive": archive, "port_route": PORTS, "held_service": HOLD, "probe_clock_service": PROBE_CLOCK,
                  "probe_bins": PROBE_BINS, "initial_probe_store_rung": COLD_STORE, "aperture": APERTURE,
                  "seeds": SEEDS, "starts_per_quadrature": STARTS,
                  "sweeps": [run_panel(*panel, permutations, moves, field) for panel in panels]})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != result:
        raise SystemExit("Held X probe and store comparison differs from the receipt")
    print("Verified held X probe impulses, separately clocked store and same-arrival phase counts.")


if __name__ == "__main__":
    main()
