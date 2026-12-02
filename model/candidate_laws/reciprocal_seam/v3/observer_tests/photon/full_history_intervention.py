"""Replay the full Level 202 central history for two preparations on a closed booking."""
import argparse
import json
from math import cos, pi, sin, sqrt
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ....coupled.spin_test.archive import random_words
from ....coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES
from ....experiments.neutral_current.native_preparation import TABLE_HASH
from ...level202_observer import file_hash

HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1]
# Every material column read by level202_observer.cpp::read_enrollment.
JOURNAL_COLUMNS = [0, *range(4, 14), 47]


def prepared_rows(source, peer, slot, trial, analyzer, length, probabilities, uniforms):
    """Evaluate all word-dependent reads of one granted held-stock preparation."""
    active, receiving = source.copy(), peer.copy()
    active[29:31] = [trial, analyzer]
    for arm in range(2):
        active[31 + arm] = uniforms[50 + arm] < np.clip(probabilities[trial, analyzer, arm], 0, 1)
    # Native single-port turns have forward and inverse exposure; two-port words use two units.
    if trial == 0:
        ticks = 0
    elif trial <= 24:
        ticks = 1 if trial % 2 else 11
    else:
        ticks = 2
    outbound = 12 * length + ticks + 12
    returned = outbound + 12 * length
    hand = 0
    for arm, interval in enumerate((outbound, returned)):
        phase = (5 - sqrt(5)) / 2 * interval * pi / 6
        for axis, quadrature in enumerate((cos(phase), sin(phase))):
            if uniforms[34 + 2 * arm + axis] < 1 / 6 + quadrature / (4 * sqrt(3)):
                hand |= 1 << (2 * arm + axis)
    active[33] = hand
    active[40:44] = list(struct.pack('<HH', outbound, returned))
    receiving[37 + slot] = 8 | (int(active[31]) << 1) | int(active[32])
    return active, receiving


def compare(material, tables):
    material = material.resolve()
    register = json.loads((V3 / 'runs/level202-r3000/level202-central.json').read_text())
    selection = json.loads((HERE / 'two-path-emission.json').read_text())
    selected = selection['panels'][1]
    witness = selected['first_changed_corrected_bit_control']
    n = register['buffered_owners']
    input_pins = {name: register['inputs_sha256'][name] for name in
                  ('keys.u64', 'rows.u8', 'reverse.u8', 'neighbors.u32', 'core-mask.u8')}
    for name, pin in input_pins.items():
        if file_hash(material / name) != pin:
            raise ValueError(f'Changed slice input: {name}')
    if file_hash(tables) != TABLE_HASH:
        raise ValueError('Changed response table')
    table = tables.read_bytes()
    keys = np.memmap(material / 'keys.u64', mode='r', dtype='<u8', shape=(n,))
    rows = np.memmap(material / 'rows.u8', mode='r', dtype='u1', shape=(n, 48))
    neighbors = np.memmap(material / 'neighbors.u32', mode='r', dtype='<u4', shape=(n, 3))
    offsets = [selected['source_offset'], selected['booked_peer_offset'], selection['receiver_offset']]
    indices = np.searchsorted(keys, offsets)
    if not np.array_equal(keys[indices], offsets) or len(set(offsets)) != 3:
        raise ValueError('Selected source, booked peer or central observer differs')
    source_id, peer_id, home = indices
    source, peer = rows[source_id], rows[peer_id]
    slot = selected['booked_peer_receiving_slot']
    if not (source[2] == source[22] == 1 and neighbors[source_id, source[23]] == peer_id
            and neighbors[peer_id, slot] == source_id):
        raise ValueError('Held stock or its booked route differs')
    chart = int(source[24])
    # The chart word-length table immediately precedes the 120 twelve-port permutations.
    length = table[NUMERIC_OFFSET - 120 * 12 - 120 + chart]
    probabilities = np.frombuffer(table, dtype='<f8', offset=NUMERIC_OFFSET,
                                  count=PROBABILITIES).reshape(120, 157, 24, 2)[chart]
    address = np.array([offsets[0]], dtype=np.uint64)
    uniforms = {k: (int(random_words(register['base_seed'], address, k)[0]) >> 11) * 2**-53
                for k in (34, 35, 36, 37, 50, 51)}
    baseline, baseline_peer = prepared_rows(source, peer, slot, int(source[29]), int(source[30]),
                                             length, probabilities, uniforms)
    if not np.array_equal(baseline, source) or not np.array_equal(baseline_peer, peer):
        raise ValueError('Native thresholds or complete original booking failed to reproduce')
    arms = []
    for trial, expected in [(0, witness['idle_booked_copy_byte']),
                            (witness['trial'], witness['intervention_booked_copy_byte'])]:
        active, received = prepared_rows(source, peer, slot, trial, witness['analyzer'],
                                        length, probabilities, uniforms)
        if received[37 + slot] != expected:
            raise ValueError('Matched intervention did not reproduce the changed copy')
        for changed, original in ((active, source), (received, peer)):
            if not np.array_equal(changed[JOURNAL_COLUMNS], original[JOURNAL_COLUMNS]):
                raise ValueError('Changed journal inputs require separate complete kernel runs')
        arms.append({'trial': trial, 'analyzer': witness['analyzer'],
                     'held_bits_raw_corrected': active[31:33].tolist(), 'clock_bits': int(active[33]),
                     'clock_exposures': list(struct.unpack('<HH', active[40:44])),
                     'booked_peer_copy': int(received[37 + slot]),
                     'source_columns_changed_from_release': np.flatnonzero(active != source).tolist(),
                     'peer_columns_changed_from_release': np.flatnonzero(received != peer).tolist()})
    # Only the source and receiving slot can change here. Every origin load,
    # route and primary comparison entering the journal has now been checked equal.
    with TemporaryDirectory(prefix='v3-photon-closed-history-') as temp:
        output = Path(temp)
        executable = output / 'journal'
        subprocess.run(['c++', '-O3', '-std=c++17', V3 / 'level202_observer.cpp', '-o', executable], check=True)
        run = subprocess.run([executable, material, str(n), str(home), output],
                             check=True, capture_output=True, text=True)
        history = json.loads(run.stdout)
        digest = file_hash(output / 'origins.bin')
    receipt_fields = ('origin_count', 'last_exact_version', 'first_halo_version')
    if digest != register['raw_origin_rows_sha256'] or any(history[k] != register[k] for k in receipt_fields):
        raise ValueError('Full central history differs from the registered native receipt')
    return {'source_offset': offsets[0], 'booked_peer_offset': offsets[1], 'observer_0_offset': offsets[2],
            'buffered_observers': n, 'reporting_observers': register['reporting_owners'],
            'identical_material_columns_read_by_journal': JOURNAL_COLUMNS, 'arms': arms,
            'shared_central_output': {'origin_count': history['origin_count'], 'last_exact_version': history['last_exact_version'],
                                      'first_halo_version': history['first_halo_version'], 'raw_origin_rows_sha256': digest},
            'input_sha256': {**input_pins, 'native_response_table': TABLE_HASH},
            'scope': 'Native terminal word intervention on a fixed closed preparation and its original detector draws. '
                     'Both arms have identical inputs to the complete observer-0 kernel; one shared kernel evaluation '
                     'regenerates every reported origin, value, version and ingress for both.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('material', type=Path)
    parser.add_argument('tables', type=Path)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    result = compare(args.material, args.tables)
    if args.verify:
        if result != json.loads((HERE / 'full-history-intervention.json').read_text()):
            raise ValueError('Full-history replay differs from the registered result')
    else:
        print(json.dumps(result, indent=2))
