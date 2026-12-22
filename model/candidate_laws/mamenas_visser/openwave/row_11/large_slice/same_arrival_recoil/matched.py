"""Test a native same-cell path with exactly matched arrival clock gaps."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ..lepton_search.composed_clock import phase_calibration
from ..recoil_search import measure as recoil
from . import energy, joint


HERE = Path(__file__).resolve().parent
SEEDS = (412341, 412342)


def matched_turns(mark, banks):
    seams = recoil.held.law.LABELLING
    counts = [set(np.minimum(recoil.held.POPCOUNT[column], 4)) - {0} for column in banks.T]
    for first, ab in enumerate(seams):
        if mark not in ab:
            continue
        b = next(port for port in ab if port != mark)
        for second, bc in enumerate(seams):
            shared = counts[first] & counts[second]
            if b in bc and mark not in bc and shared:
                count = int(max(shared))
                c = next(port for port in bc if port != b)
                return (mark, b, c), (first, second), ((*ab, count), (*bc, count))
    raise ValueError('no same-cell path with a matched archived setting')


def run(records, topology):
    source, paths, _ = recoil.archived_paths(records, topology)
    path, _, marked = paths[0]
    owner, mark = path[0]
    top = recoil.held.Topology.load(topology)
    source_index = top.owners.index(int(owner))
    with records.open('rb') as stream:
        archive = recoil.held.RecordArchive(stream)
        core = np.flatnonzero(top.distance <= archive.metadata['radius'])
        row = int(np.searchsorted(core, source_index))
        assert core[row] == source_index
        assert int(archive.map_array('words')[row]) == 1 << mark
        banks = archive.map_array('sign_banks')[:, row, :30].copy()
    ports, seams, settings = matched_turns(mark, banks)
    assert all(recoil.orientation(*case[:2]) == 'neighbor' for case in settings)
    drives = tuple(recoil.held.sim.rotation(*case) for case in settings)
    words = drives[0], drives[0], drives[1]
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    clocks = [phase_calibration(words, rng) for rng in rngs]
    frames = clocks[0][0]
    admission = abs(frames[0][3:, 3:].conj().T @ marked[3:])**2
    # The two internal seams at the same contrast have identical squared
    # clock gaps by their common native angle class. Keep the degenerate
    # frequencies together in the shared detector bin.
    law = joint.joint_law(frames, drives, 3)['ordinal']
    labs = []
    for rng, (_, _, calibration) in zip(rngs, clocks, strict=True):
        readings = joint.arrival_clock_reads(calibration)
        assert abs(readings[0]['gap'] - readings[1]['gap']) < recoil.TOL
        assert max(r['interval_99'][0] for r in readings) < min(r['interval_99'][1] for r in readings)
        labs.append({'charged_clocks': readings,
                     'counts': {'3': {'ordinal': joint.count_bank(rng, law, admission)}}})
    contrast = {label: joint.compare([{'labs': labs}], 3, 'ordinal', (3, 4), i)
                for i, label in enumerate(joint.SELECTORS['ordinal'])}
    operations = list(energy.booked_operations(drives))
    work = [energy.station(np.random.default_rng(seed), drives, marked, operations)
            for seed in energy.SEEDS]
    zero_kick = {
        arm: [next(p['positive_marked_C_fraction'] for p in lab['arms'][arm]['plates']
                   if p['plate'] == 0) for lab in work] for arm in ('active', 'parked')
    }
    result = dict(source=source, owner=owner, ports=ports, bookings=settings,
                  archived_masks=banks[:, seams].tolist(), seeds=SEEDS,
                  work_seeds=energy.SEEDS, joint_shots=joint.SHOTS, count_family=joint.FAMILY,
                  joint_count_axes=['kick', 'source line', 'sign word', 'clock line', 'aperture sign'],
                  kicks=recoil.KICKS.tolist(), sign_order=list(product((1, -1), repeat=3)),
                  labs=labs, stopped_work_records=work,
                  summary=dict(held_phase_contrasts=contrast, zero_kick_marked_rises=zero_kick))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', type=Path)
    parser.add_argument('topology', type=Path)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = run(args.records, args.topology)
    path = HERE / 'matched.json.gz'
    payload = (json.dumps(result, separators=(',', ':'), allow_nan=False) + '\n').encode()
    if args.write:
        path.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(path.read_bytes()) != payload:
        raise SystemExit('Matched clock control records differ')
    print(json.dumps(result['summary'], indent=2))


if __name__ == '__main__':
    main()
