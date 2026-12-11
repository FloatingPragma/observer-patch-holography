"""Check the four-colour experiment by constructing the determinant in the stock basis."""

import argparse
import hashlib
import json
import math
import struct
from fractions import Fraction
from itertools import permutations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MANIFEST = 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_archive(directory, report):
    raw = (directory / 'manifest.json').read_bytes()
    require(hashlib.sha256(raw).hexdigest() == MANIFEST, 'Run manifest differs')
    manifest = json.loads(raw)
    require((manifest['run'], manifest['release']) == (report['run'], report['release']), 'Wrong run')
    material = directory / 'material'
    summary = (material / 'electric-summary.json').read_bytes()
    entry = manifest['files'][manifest['run'] + '/material/electric-summary.json']
    require(hashlib.sha256(summary).hexdigest() == entry['sha256'], 'Wrong preparation summary')
    require(json.loads(summary)['stock_read'] == 'sharp charge on matched maximally entangled singles; both strict endpoints share one joint outcome', 'Different stock preparation')

    def record(filename, layout, row):
        size = struct.calcsize(layout)
        with (material / filename).open('rb') as handle:
            handle.seek(size * row)
            return struct.unpack(layout, handle.read(size))

    for path in [report['lower'], report['upper']]:
        charges = [record('electric.i8', '<8b', row)[6] for row in path['rows']]
        require(charges == path['charges_thirds'], 'Weak endpoint or rim charge differs')
    for home in report['homes']:
        row = home['row']
        require(record('core-mask.u8', 'B', row) == (1,), 'Outside the certified core')
        require(record('keys.u64', '<Q', row) == (home['offset'],), 'Wrong owner')
        require(record('rows.u8', '48B', row)[:3] == (1, 1, 1), 'Unretained stock')
        require(record('electric.i8', '8b', row)[5:7] == (1, 1), 'Charge differs')
    for gate in report['gateways']:
        for near, far, slot, back in [('first', 'second', 'slot', 'reverse_slot'), ('second', 'first', 'reverse_slot', 'slot')]:
            row, i = gate[near + '_row'], gate[slot]
            require(record('neighbors.u32', '<3I', row)[i] == gate[far + '_row'], 'Wrong neighbour')
            require(record('reverse.u8', '3B', row)[i] == gate[back], 'Wrong facing slot')
            require(record('ports.u8', '3B', row)[i] == gate[near + '_material_port'], 'Wrong material port')
            require(record('rows.u8', '48B', row)[4+i] == gate[near + '_receipt'], 'Gateway disagrees')
            require(record('electric.i8', '8b', row)[i] == gate[near + '_primary_thirds'], 'Electrode disagrees')


def check_detector():
    # The compiled route flag is checked against the colour determinant constructed without any routes.
    epsilon = np.zeros((3, 3, 3), dtype=int)
    for word in permutations(range(3)):
        inversions = sum(x > y for i, x in enumerate(word) for y in word[i+1:])
        epsilon[word] = (-1)**inversions
    identity = np.eye(3, dtype=int)
    six_projector = np.outer(epsilon, epsilon)
    partial = np.trace(six_projector.reshape(9,3,9,3), axis1=1, axis2=3)
    swap = np.eye(9, dtype=int).reshape(3,3,3,3).swapaxes(0,1).reshape(9,9)
    require(np.array_equal(partial, np.eye(9, dtype=int) - swap), 'Pair effect differs')
    left, right = np.kron(six_projector, identity), np.kron(identity, six_projector)
    for a, b in ((left, right), (right, left)):
        require(np.array_equal(a @ a, 6*a), 'Flag is not repeatable')
        require(np.array_equal(a @ b @ a, 4*a), 'Shifted flag overlap differs')
    independent = Fraction(int(np.trace(left)), 6*81)
    pair = np.zeros(9, dtype=int)
    pair[1], pair[3] = 1, -1
    anti = Fraction(int(pair @ partial @ pair), 18 * int(pair @ pair))
    pair[3] = 1
    sym = Fraction(int(pair @ partial @ pair), 18 * int(pair @ pair))
    overlap = Fraction(4, 36)
    return {'left_then_neighbour': [independent, 1, overlap, overlap], 'right_fresh': [independent],
            'left_antisymmetric_pair': [anti], 'left_symmetric_pair': [sym]}


def verify(directory=None):
    report = json.loads((HERE / 'readings.json').read_bytes())
    require(report['manifest_sha256'] == MANIFEST and report['component'] == 79044077650042, 'Wrong archived witness')
    require(report['protocol_sha256'] == hashlib.sha256((HERE / 'PROTOCOL.md').read_bytes()).hexdigest(), 'Changed protocol')
    if directory:
        verify_archive(directory, report)
    forecasts = check_detector()
    require(report['readings'].keys() == forecasts.keys(), 'Missing or extra bank')
    family = sum(map(len, forecasts.values()))
    require(family == report['simultaneous_stages'] == 7, 'Wrong interval family')
    for bank, probabilities in forecasts.items():
        offered = 262144
        for i, (r, p) in enumerate(zip(report['readings'][bank], probabilities, strict=True)):
            require(r['offered'] == offered and Fraction(r['forecast']) == p, 'Forecast or denominator differs')
            triple = [228, 248, 200] if bank != 'right_fresh' and i != 2 else [248, 200, 20]
            require(r['triple'] == triple and r['flag_owner_row'] == triple[1], 'Wrong aperture')
            stream = hashlib.shake_256(f'oph.rim.singlet.v1/{bank}/{i}'.encode()).digest(4*offered)
            words = np.frombuffer(stream, dtype='<u4').astype(np.uint64)
            count = int(np.count_nonzero(words*p.denominator < p.numerator*2**32))
            require((r['accepted'], r['refused']) == (count, offered-count), 'Count differs')
            radius = math.sqrt(math.log(2*family/.01)/(2*offered)) + 2**-32
            bounds = [max(0, count/offered-radius), min(1, count/offered+radius)]
            require(np.allclose(bounds, r['simultaneous_99'], rtol=0, atol=1e-14), 'Interval differs')
            require(bounds[0] <= float(p) <= bounds[1], 'Held sampling interval missed the forecast')
            offered = count


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, help='Path to the mounted level202-r7904 run')
    verify(parser.parse_args().archive)
    print('Verified both complete colour operators, seven detector stages and their counts.')
