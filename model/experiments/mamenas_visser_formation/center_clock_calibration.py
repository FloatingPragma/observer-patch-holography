"""Test fixed-frame modular time and read the phase side of a Planck clock."""

import argparse
from math import sqrt
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from model.candidate_laws.mamenas_visser.openwave.clock_readout import (
    angle_read,
    material_hand,
    signed_error,
)

from .center_clock import CLOCK_PORT, decode, trace_angle
from .dynamic_slice import rotation
from .lss202_records import RecordArchive


HERE = Path(__file__).resolve().parent
SEEDS = (457727, 457799)
PHASE_SHOTS = 2**26
ORDER_SHOTS = 2**29
FAMILY = 64
PLANCK_TIME_SECONDS = 5.391247e-44


def first_two_banks(records, owner):
    selected = []
    with records.open('rb') as stream:
        archive = RecordArchive(stream)
        row = archive.owner_row(owner)
        banks = archive.map_array('sign_banks')[:, row, :30]
        for sweep, bank in enumerate(banks, 1):
            order = range(30) if sweep % 2 else reversed(range(30))
            for seam in order:
                edge = mv.LABELLING[seam]
                word = int(bank[seam])
                if CLOCK_PORT in edge and word:
                    selected.append(dict(sweep=sweep, edge=edge, bank=word,
                                         count=min(4, word.bit_count())))
                    if len(selected) == 2:
                        return selected
    raise ValueError('central clock has fewer than two nonzero comparison banks')


def flags(seed, probabilities):
    rng = np.random.default_rng(seed)
    counts = rng.binomial(ORDER_SHOTS, probabilities)
    radius = signed_error(ORDER_SHOTS, FAMILY) / 2
    difference = float((counts[1] - counts[0]) / ORDER_SHOTS)
    return dict(counts=counts.tolist(), reversed_minus_archived=[difference-2*radius, difference+2*radius])


def reference(seam, sector):
    block = slice(3*sector, 3*sector+3)
    exact = float(trace_angle(rotation(*seam, 4)[block, block].real))
    labs = []
    for seed in SEEDS:
        banks = material_hand(seam, sector, sqrt(2), 1,
                              np.random.default_rng(seed + 1000*sector), PHASE_SHOTS)
        interval = angle_read(banks, FAMILY)
        assert interval[0] * interval[1] > 0
        low, high = sorted(map(abs, interval))
        assert low < exact < high
        labs.append(dict(banks=banks, interval_99=[low, high]))
    return dict(sector=sector, phase_gap=exact, labs=labs)


def run(records, topology):
    clock = decode(records, topology)
    sector = clock['sector_word'] >> CLOCK_PORT & 1
    bookings = first_two_banks(records, int(clock['owner']))
    turns = [rotation(*entry['edge'], entry['count']).real for entry in bookings]
    first, second = turns
    archived, reversed_order = second @ first, first @ second
    ground = 3*sector
    click = [float(1-turn[ground, ground]**2) for turn in (archived, reversed_order)]
    assert click[0] < click[1]
    replay = [flags(seed, click) for seed in SEEDS]
    assert all(lab['reversed_minus_archived'][0] > 0 for lab in replay)
    incident = next(edge for edge in mv.LABELLING if CLOCK_PORT in edge)
    steps = np.array([entry['count'] / 2 for entry in bookings])
    first_two_visits = float(np.sqrt(steps*(4+steps)/12).sum())
    return dict(
        owner=clock['owner'], topology_digest=clock['topology_digest'],
        source_array_hashes=clock['source_array_hashes'], clock_port=CLOCK_PORT, sector=sector,
        first_two_banks=bookings, clock_reading_in_either_order=first_two_visits,
        order_control=dict(seeds=SEEDS, shots=ORDER_SHOTS, arms=['archive order', 'reverse order'],
                           exact_click_probabilities=click, labs=replay,
                           occupied_block_commutator_norm=float(np.linalg.norm(
                               (archived-reversed_order)[ground:ground+3, ground:ground+3]))),
        phase_reference=dict(seam=incident, capped_count=4, seeds=SEEDS,
                             shots_per_quadrature=PHASE_SHOTS, family=FAMILY,
                             gaps=[reference(incident, s) for s in (0, 1)]),
        planck_hypothesis=dict(seconds_per_visit=PLANCK_TIME_SECONDS,
                              last_center_reference_visits=clock['clock_port_reference_visits_by_sweep'][-1],
                              last_center_elapsed_seconds=PLANCK_TIME_SECONDS *
                              clock['clock_port_reference_visits_by_sweep'][-1]),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', type=Path)
    parser.add_argument('topology', type=Path)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    text = json.dumps(run(args.records, args.topology), indent=2, allow_nan=False) + '\n'
    path = HERE / 'center_clock_calibration.json'
    if args.write:
        path.write_text(text)
    elif path.read_text() != text:
        raise SystemExit('Center clock calibration differs from the receipt')
    print(text, end='')


if __name__ == '__main__':
    main()
