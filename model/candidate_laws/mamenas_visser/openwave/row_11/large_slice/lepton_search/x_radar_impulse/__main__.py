"""Try to range the held X phase as a physical planar impulse."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .....observer_atlas.smart_batch.records import counts, radius
from .....row_20.independent_rod.measure import echo, graph
from ..persistent_x_loop.__main__ import PORTS, archive_panels, lab, turn_axes, visit_permutations
from ..x_dressed_translation.__main__ import LEVELS, compare, cut_preparation, marked_words
from ..x_kinetic_range.__main__ import APERTURE, plain
from ..x_probe_work.__main__ import HOLD, booked_turn, fixed_reader, probe_columns


OUT = Path(__file__).with_name("receipt.json")
PROBE_RECEIPT = Path(__file__).parent.parent / "x_probe_work" / "receipt.json"
SEEDS = (111181, 111187)
OFFERS = 2**27
TOL = 2e-11
UNIT = Fraction(1, 3)
LIFTS = ((UNIT, UNIT), (UNIT + 1, UNIT))
PULSE_ACCEPTANCE = 4 / 9


def edge_phases(u, v):
    """Directed projections in turns on the three sides of a closed triangle."""
    return (u, v, -u - v)


def phase_words(phases):
    return [sum(phases[:int(level) % 3]) for level in LEVELS]


def calibrate_lifts():
    first, second = [edge_phases(*item) for item in LIFTS]
    assert all((a - b).denominator == 1 for a, b in zip(first, second, strict=True))
    assert all((a - UNIT).denominator == 1 for a in first)
    words = [phase_words(phase) for phase in (first, second)]
    assert all((a - b).denominator == 1 for a, b in zip(*words, strict=True))
    assert all((phase - UNIT * int(level)).denominator == 1
               for level, phase in zip(LEVELS, words[0], strict=True))
    squares = [Fraction(4, 3) * (u**2 + u*v + v**2) for u, v in LIFTS]
    assert squares == [Fraction(4, 9), Fraction(28, 9)]
    assert (first[0] - second[0]) / 2 == -Fraction(1, 2)
    return (first, second), words, squares


def keyed_ranges(rng, neighbors, owner):
    observations = {}
    for left, right, via in zip(PORTS, (*PORTS[1:], PORTS[0]), (*PORTS[2:], *PORTS[:2]), strict=True):
        for sender, receiver in ((left, right), (right, left)):
            a, b, c = ((owner, node) for node in (sender, receiver, via))
            direct = echo([a, b], neighbors, rng)
            detour = echo([a, c, b], neighbors, rng)
            cut = echo([a, b], neighbors, rng, cut=True)
            assert (direct["roundtrip_ticks"], detour["roundtrip_ticks"], cut["roundtrip_ticks"]) == (2, 4, None)
            assert not any(record["wrong"] for record in (direct, detour, cut))
            observations[f"{sender}_to_{receiver}"] = {"direct": direct, "other_two_sides": detour, "cut": cut}
    return observations


def read_edge_wave(prepared, visits, permutations):
    links = np.eye(12, dtype=int)
    moves = np.column_stack([links[end] - links[start]
                             for start, end in zip(PORTS, (*PORTS[1:], PORTS[0]), strict=True)])
    words = marked_words(prepared, permutations, moves)
    byte, hold, _ = booked_turn(HOLD, visits)
    transported = np.stack([turn_axes(word, HOLD, hold) for word in words])
    read = fixed_reader(transported, permutations)
    return byte, [read * (LEVELS % len(PORTS) == i) for i in range(len(PORTS))]


def phase_count(rng, material, readers, encounter_probability, expected_angle):
    result = []
    for reader in readers:
        rows = []
        dials, radii = [], []
        for phase in (1, -1j):
            law = compare(material, reader, phase)
            bank = counts(rng, np.r_[encounter_probability * law, 1 - encounter_probability], OFFERS)
            kept = int(bank[:3].sum())
            dial = (int(bank[0]) - int(bank[1])) / kept
            allowance = radius(kept, width=2)
            assert abs(dial - (law[0] - law[1])) <= allowance
            dials.append(dial)
            radii.append(allowance)
            rows.append(bank.tolist())
        error = float(np.arcsin(np.linalg.norm(radii) / np.linalg.norm(dials)))
        angle = float(np.arctan2(dials[1], dials[0]))
        assert abs(angle - expected_angle) <= error
        result.append({"counts_plus_minus_analyzer_refused_preparation_refused": rows,
                       "angle_radians": angle, "angle_radius": error})
    return result


def run_panel(day, orientation, incoming, visits, permutations, neighbors, owner, lifted_words, previous):
    prepared, _ = cut_preparation(incoming, visits, orientation, permutations)
    byte, readers = read_edge_wave(prepared, visits, permutations)
    assert byte == int(previous["held_byte"], 16)
    # Enroll only the previously read positive probe bin. Change which side
    # is offered to the phase reader, leaving the pulse and the hold fixed.
    offered = probe_columns(True)[:, 2, 1] / np.sqrt(len(LEVELS))
    np.testing.assert_allclose(np.linalg.norm(offered)**2, PULSE_ACCEPTANCE, atol=TOL, rtol=0)
    material = offered / np.linalg.norm(offered)
    amplitude = np.vdot(material, sum(readers) @ material)
    np.testing.assert_allclose([amplitude.real, amplitude.imag],
                               previous["exact_terminal_quadratures"]["probe_and_held_X"]["1"], atol=TOL, rtol=0)
    for phases in lifted_words:
        wave = np.exp(-2j * np.pi * np.asarray(phases, dtype=float)) / np.sqrt(len(LEVELS))
        np.testing.assert_allclose(wave * (material[0] / wave[0]), material, atol=TOL, rtol=0)
    standing = np.ones(len(LEVELS)) / np.sqrt(len(LEVELS))
    banks = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, day])
        banks.append({
            "independent_rod": keyed_ranges(rng, neighbors, owner),
            "X_phase_by_side": phase_count(rng, material, readers, APERTURE * PULSE_ACCEPTANCE, 2 * np.pi / 3),
            "parked_probe_phase_by_side": phase_count(rng, standing, readers, APERTURE, 0),
        })
    postings = dict(visits)
    side_bytes = [f"{postings[lab.law.LABELLING.index(tuple(sorted((a, b))))]:02x}"
                  for a, b in zip(PORTS, (*PORTS[1:], PORTS[0]), strict=True)]
    return {"sweep": day, "held_byte": f"{byte:02x}", "side_posting_bytes": side_bytes, "banks": banks}


def midpoint_control(phases):
    """The proposed half-side read discriminates these two planar lifts."""
    angles = [float(choice[0]) * np.pi for choice in phases]
    contrast = [float(np.sin(angle)) for angle in angles]
    np.testing.assert_allclose(contrast, [np.sqrt(3) / 2, -np.sqrt(3) / 2], atol=TOL, rtol=0)
    return contrast


def run():
    panels, archive = archive_panels()
    source = PROBE_RECEIPT.read_bytes()
    probe = json.loads(source)
    assert probe["archive"] == archive
    predecessor = {panel["sweep"]: panel for panel in probe["sweeps"]}
    permutations = visit_permutations()
    owner = lab.ROWS[0]
    neighbors = graph([owner], [])
    phases, words, squares = calibrate_lifts()
    return plain({
        "archive": archive, "probe_receipt_sha256": sha256(source).hexdigest(),
        "row": owner, "face_order": PORTS, "seeds": SEEDS, "phase_offers_per_side_and_quadrature": OFFERS,
        "phases_in_turns_by_side_for_each_lift": [[str(t) for t in item] for item in phases],
        "phases_in_turns_by_word_for_each_lift": [[str(t) for t in item] for item in words],
        "squared_impulses_in_2pi_hbar_per_side_units": list(map(str, squares)),
        "supplied_half_side_sine_predictions": midpoint_control(phases),
        "sweeps": [run_panel(*panel, permutations, neighbors, owner, words, predecessor[panel[0]])
                   for panel in panels],
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != result:
        raise SystemExit("Held X radar and phase comparison differs from the receipt")
    print("Verified keyed ranges, side-by-side X phase counts and two exact planar impulse lifts.")


if __name__ == "__main__":
    main()
