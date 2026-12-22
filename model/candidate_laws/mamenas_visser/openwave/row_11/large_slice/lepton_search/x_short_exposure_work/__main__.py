"""Read short-exposure arrival words on the original held 10M X preparation."""

import argparse
from fractions import Fraction
import json
from math import ceil, factorial, floor, sqrt
from pathlib import Path

import numpy as np

from .....observer_atlas.smart_batch.records import counts, radius
from ..persistent_x_loop.__main__ import PORTS, archive_panels, branch_instrument, graph_meters, visit_permutations
from ..x_dressed_translation.__main__ import LEVELS, cut_preparation, electric_ledger, marked_words, step_reader
from ..x_kinetic_range.__main__ import APERTURE, laplacian, plain
from ..x_passive_calorimetry.__main__ import clock_read, posted_clock


OUT = Path(__file__).with_name("receipt.json")
SEEDS = (111041, 111047)
STARTS = 2**38
EXPOSURES = (Fraction(1, 4), Fraction(1, 2))
DEGREE = 9
TOL = 2e-11
HOME = 3
DISTANCE_TWO = np.flatnonzero(abs(LEVELS) == 2)


def marked_terminal_bins(wave, reference):
    """Project the original mark on each jointly specified address and three links."""
    bins = []
    for level in LEVELS:
        winding, address = divmod(int(level), len(PORTS))
        links = winding + (np.arange(3) < address) + 1
        sectors = [slice(None, 3)] * 3
        sectors[address] = slice(3, None)
        block = wave[(*sectors, *links)]
        marked = np.tensordot(reference.conj(), block, axes=(0, address))
        bins.append(np.linalg.norm(marked)**2)
    return np.array(bins)


def exact_bounds(matrix, exposure):
    """Enclose both distance-two clicks by rational Taylor and remainder bounds."""
    n = len(matrix)
    power = np.eye(n, dtype=int).astype(object)
    real = power[:, HOME].copy()
    imaginary = np.zeros(n, dtype=object)
    for order in range(1, DEGREE + 1):
        power = matrix @ power
        column = power[:, HOME] * (exposure**order / factorial(order))
        if order % 2 == 0:
            real += (-1)**(order // 2) * column
        else:
            imaginary += (-1)**((order + 1) // 2) * column
    # Each row is a positive diagonal degree with the same off-diagonal sum in
    # magnitude. The maximal absolute row sum bounds the Hermitian norm.
    norm = 2 * max(matrix.diagonal())
    error = (exposure * norm)**(DEGREE + 1) / factorial(DEGREE + 1)
    center = 0
    margin = 0
    for dest in DISTANCE_TWO:
        a, b = real[dest], imaginary[dest]
        center += a**2 + b**2
        margin += 2 * (abs(a) + abs(b)) * error + error**2
    return max(0, center - margin), min(1, center + margin)


def arrival_mode(matrix, exposure):
    energies, basis = np.linalg.eigh(matrix)
    return basis @ (np.exp(-1j * float(exposure) * energies) * basis[HOME])


def terminal_law(matrix, exposure, words, reference):
    """Evolve with the calibrated guide and contact the same endpoint reader."""
    guide = np.asarray(matrix, dtype=float)
    mode = arrival_mode(guide, exposure)
    wave = np.tensordot(mode, words, axes=(0, 0))
    probabilities = marked_terminal_bins(wave, reference)
    np.testing.assert_allclose(probabilities, abs(mode)**2, atol=TOL, rtol=0)
    # A common energy offset contributes only a global phase to this reader.
    shifted = arrival_mode(guide + 2 * np.eye(len(guide)), exposure)
    np.testing.assert_allclose(shifted, np.exp(-2j * float(exposure)) * mode, atol=TOL, rtol=0)
    enclosure = exact_bounds(matrix, exposure)
    lo, hi = map(float, enclosure)
    assert lo <= probabilities[DISTANCE_TWO].sum() <= hi
    return probabilities, enclosure


def draw(rng, probabilities, energies):
    refusal = 1 - APERTURE * float(probabilities.sum())
    bank = counts(rng, np.r_[APERTURE * probabilities, refusal], STARTS)
    accepted = int(bank[:-1].sum())
    arrivals = int(bank[DISTANCE_TWO].sum())
    rate, error = arrivals / accepted, radius(accepted)
    assert abs(rate - float(probabilities[DISTANCE_TWO].sum())) <= error
    field = float(bank[:-1] @ energies / accepted)
    field_error = radius(accepted, width=float(max(energies) - min(energies)))
    assert abs(field - float(probabilities @ energies)) <= field_error
    return {
        "terminal_counts_in_word_order": bank[:-1].tolist(),
        "refused": int(bank[-1]),
        "two_step_rate_interval": outward([max(0, rate - error), min(1, rate + error)]),
        "electric_field_increment": field,
        "electric_field_increment_radius": field_error,
    }


def ratio(first, second):
    assert first[0] > 0
    return [second[0] / first[1], second[1] / first[0]]


def outward(interval):
    scale = 10**11
    return [floor(interval[0] * scale) / scale, ceil(interval[1] * scale) / scale]


def run_panel(day, orientation, incoming, visits, permutations, rhs, divergence, moves, field):
    ordinary = branch_instrument(incoming, visits, orientation, "ordinary", "x", permutations, rhs, divergence)
    assert ordinary["return_with_zero_link_displacement"] == 1
    assert not any(ordinary["Gauss_mismatch_by_appointment"])
    prepared, reference = cut_preparation(incoming, visits, orientation, permutations)
    words = marked_words(prepared, permutations, moves)
    step = step_reader(words, orientation, permutations)
    laplacians = [laplacian(shift) for shift in (step, step @ step)]
    # Recover the verified integer reader before constructing rational matrices.
    integers = np.rint(laplacians)
    np.testing.assert_allclose(integers, laplacians, atol=TOL, rtol=0)
    first, second = integers.astype(int).astype(object)
    assert first[HOME + 2, HOME] == 0
    assert (first @ first)[HOME + 2, HOME] == 1
    assert second[HOME + 2, HOME] == -1
    guides = {"one_step": Fraction(7, 12) * first, "one_and_two_steps": Fraction(7, 32) * (first + second)}
    standing = np.ones(len(LEVELS))
    quarter = np.array([(-1j)**int(level) for level in LEVELS]) / sqrt(len(LEVELS))
    for matrix in guides.values():
        guide = np.asarray(matrix, dtype=float)
        np.testing.assert_allclose(guide @ standing, 0, atol=TOL, rtol=0)
        np.testing.assert_allclose(np.vdot(quarter, guide @ quarter), 1, atol=TOL, rtol=0)
    parked = marked_terminal_bins(prepared, reference)
    stepped = words[HOME + orientation]
    contact = sum(marked_terminal_bins((prepared + sign * stepped) / 2, reference) for sign in (1, -1))
    np.testing.assert_allclose(parked, np.eye(len(LEVELS))[HOME], atol=TOL, rtol=0)
    np.testing.assert_allclose(contact, (parked + np.eye(len(LEVELS))[HOME + orientation]) / 2,
                               atol=TOL, rtol=0)
    laws = {name: [terminal_law(matrix, t, words, reference) for t in EXPOSURES]
            for name, matrix in guides.items()}
    exact_ratios = {name: ratio(*(enclosure for _, enclosure in arms)) for name, arms in laws.items()}
    assert exact_ratios["one_and_two_steps"][1] < exact_ratios["one_step"][0]
    clock = posted_clock(visits)
    exposure_services = [float(t) / clock[-1] for t in EXPOSURES]
    banks = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, day])
        ruler = clock_read(rng, clock)
        arrival = {name: [draw(rng, law, field) for law, _ in arms] for name, arms in laws.items()}
        controls = {name: draw(rng, law, field) for name, law in (("parked", parked), ("one_contact", contact))}
        assert all(sum(value["terminal_counts_in_word_order"][i] for i in DISTANCE_TWO) == 0
                   for value in controls.values())
        ratios = {name: ratio(*(arm["two_step_rate_interval"] for arm in arms)) for name, arms in arrival.items()}
        assert ratios["one_and_two_steps"][1] < ratios["one_step"][0]
        banks.append({"clock": ruler, "arrivals": arrival, "controls": controls,
                      "ratio_intervals": {name: outward(interval) for name, interval in ratios.items()}})
    return {
        "sweep": day,
        "orientation": orientation,
        "ordinary_zero_link_return": ordinary["return_with_zero_link_displacement"],
        "archived_clock_byte": f"{clock[0]:02x}",
        "exposure_in_booked_services": exposure_services,
        "exact_two_step_probability_enclosures": {name: [outward(band) for _, band in arms]
                                                 for name, arms in laws.items()},
        "exact_ratio_enclosures": {name: outward(interval) for name, interval in exact_ratios.items()},
        "exact_electric_field_increment": {name: [float(law @ field) for law, _ in arms]
                                          for name, arms in laws.items()},
        "banks": banks,
    }


def run():
    panels, archive = archive_panels()
    permutations = visit_permutations()
    links, rhs, divergence = graph_meters()
    eye = np.eye(12, dtype=int)
    moves = np.column_stack([eye[end] - eye[start]
                             for start, end in zip(PORTS, (*PORTS[1:], PORTS[0]), strict=True)])
    field = np.array(electric_ledger(links, moves)["electric_energy_over_initial_reference_by_word"])
    destinations = []
    for level in LEVELS:
        winding, address = divmod(int(level), len(PORTS))
        destinations.append([PORTS[address], (winding + (np.arange(3) < address)).tolist()])
    return plain({
        "archive": archive,
        "distance_word_levels": LEVELS,
        "port_and_signed_links_by_word": destinations,
        "preparation_acceptance": APERTURE,
        "exposure_radians_in_posted_gap_units": [str(t) for t in EXPOSURES],
        "taylor_polynomial_degree": DEGREE,
        "seeds": SEEDS,
        "sampled_prep_offers_each": STARTS,
        "electric_field_increment_by_word": field,
        "sweeps": [run_panel(*panel, permutations, rhs, divergence, moves, field) for panel in panels],
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != result:
        raise SystemExit("Held X short-exposure arrival evidence differs from the receipt")
    print("Verified short-exposure X arrivals, the marked-word controls and the electric-field ledger.")


if __name__ == "__main__":
    main()
