"""Decode only facing electric electrodes at gates selected by the material book."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUN = 'level202-r7904'
MANIFEST = 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac'
WIDTH = 4096


def require(condition, message):
    if not condition:
        raise ValueError(message)


def extract(directory):
    raw = (directory / 'manifest.json').read_bytes()
    require(sha256(raw).hexdigest() == MANIFEST, 'Run manifest differs')
    manifest = json.loads(raw)
    require(manifest['run'] == RUN and manifest['release'] == '20261203-electric-seams-v1', 'Wrong cut')
    n = manifest['owners']
    hashes = {}

    def array(name, dtype, width):
        path = directory / 'material' / name
        entry = manifest['files'][f'{RUN}/material/{name}']
        require(path.stat().st_size == entry['bytes'] == n*width*np.dtype(dtype).itemsize, 'Wrong shape')
        hashes[name] = entry['sha256']
        return np.memmap(path, mode='r', dtype=dtype, shape=(n,width))

    rows = array('rows.u8', 'u1', 48)
    adjacent = array('neighbors.u32', '<u4', 3)
    reverse = array('reverse.u8', 'u1', 3)
    core = array('core-mask.u8', 'u1', 1)
    e = array('electric.i8', 'i1', 8)
    banks = {name: [] for name in ('weak_unit', 'vacant_receiver', 'held_singles')}
    selection = {}
    for window, start in [('calibration', n//3), ('held', 2*n//3)]:
        counts = Counter()
        for a in range(start, start + WIDTH):
            if not core[a,0]:
                counts['outside_core'] += 1
                continue
            if window == 'calibration' and rows[a,0] == 0:
                for s in range(3):
                    if int(rows[a,4+s]) >> 4 != 1:
                        continue
                    b, t = int(adjacent[a,s]), int(reverse[a,s])
                    if b >= n or not core[b,0]:
                        continue
                    require(t < 3 and adjacent[b,t] == a and reverse[b,t] == s and rows[b,0] == 2 and int(rows[b,4+t]) >> 4 == 1, 'Strict facing guard disagrees')
                    banks['weak_unit'].append([a,s,b,t,int(e[a,s]),int(e[b,t])])
            if rows[a,22] != 1:
                counts['no_initiating_booking'] += 1
                continue
            s = int(rows[a,23]); require(s < 3, 'Invalid booked slot')
            b, t = int(adjacent[a,s]), int(reverse[a,s])
            if b >= n or not core[b,0]:
                counts['peer_outside_core'] += 1
                continue
            require(t < 3 and adjacent[b,t] == a and reverse[b,t] == s and rows[a,7] & (1<<s) and rows[b,7] & (1<<t), 'Broken enrollment')
            loads = [int(rows[a,0]), int(rows[b,0])]
            target = [0,1] if window == 'calibration' else [1,1]
            if rows[a,1] != loads[0] or rows[b,1] != loads[1] or sorted(loads) != target:
                counts['other_loads'] += 1
                continue
            near, i, far, j = (b,t,a,s) if loads == [1,0] else (a,s,b,t)
            require((e[near,7],e[far,7]) == (i,j), 'Booked electrodes disagree with the material book')
            values = [int(e[x,k]) for x, slot in ((near,i),(far,j)) for k in (slot,3,4)]
            banks['vacant_receiver' if window == 'calibration' else 'held_singles'].append([near,i,far,j,*values])
            counts['included'] += 1
        require(sum(counts.values()) == WIDTH, 'Missing candidate row')
        selection[window] = {'start': start, 'size': WIDTH, 'counts': dict(counts)}
    return {'release': manifest['release'], 'run': RUN, 'manifest_sha256': MANIFEST, 'source_file_sha256': hashes,
            'selection': selection, 'gate_format': 'near row, slot, far row, slot, then near and far raw electrode readings (primary only for the weak unit, otherwise primary/forward/inverse). Near is the initial vacancy in both calibration banks.', 'banks': banks}


def decode(data):
    require(data['manifest_sha256'] == MANIFEST, 'Unexpected run')
    banks = data['banks']
    def participants(bank):
        return {r[i] for r in bank for i in (0,2)}
    require(not (participants(banks['weak_unit'] + banks['vacant_receiver']) & participants(banks['held_singles'])), 'Held owners reused')
    unit_readings = Counter()
    for _,_,_,_,empty,double in banks['weak_unit']:
        require(empty != -128 and empty == -double, 'Strict electrodes disagree')
        unit_readings[empty] += 1
    require(len(unit_readings) == 2 and max(unit_readings) == 0, 'No unique weak unit')
    unit = -min(unit_readings)

    def changes(bank):
        counts = Counter()
        for _,_,_,_,a,b,c,d,e,f in bank:
            require(-128 not in (a,b,c,d,e,f) and (a,b,c) == (-d,-e,-f) and c == a, 'Facing read or inverse failed')
            counts[Fraction(b-a,unit)] += 1
        return counts

    received = changes(banks['vacant_receiver'])
    prediction = {a-b for a in received for b in received}
    held = changes(banks['held_singles'])
    show = lambda counts: {str(q): counts[q] for q in sorted(counts)}
    return {'manifest_sha256': MANIFEST, 'protocol_sha256': sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest(),
            'weak_primary_raw': show(unit_readings), 'weak_unit_raw': unit, 'vacancy_charge_in_weak_units': show(received),
            'predicted_held_steps': [str(q) for q in sorted(prediction)], 'held_steps_in_weak_units': show(held),
            'held_total': held.total(), 'outside_prediction': sum(v for k,v in held.items() if k not in prediction),
            'outside_integer_steps': sum(v for k,v in held.items() if k.denominator != 1),
            'above_one_unit': sum(v for k,v in held.items() if abs(k)>1)}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--archive', type=Path, help='Mounted level202-r7904 run directory')
    cli.add_argument('--write', action='store_true')
    args = cli.parse_args()
    gates, receipt = HERE/'gates.json', HERE/'readings.json'
    if args.write and args.archive is None:
        cli.error('--write requires the archive')
    data = extract(args.archive) if args.archive else json.loads(gates.read_bytes())
    result = decode(data)
    if args.write:
        gates.write_text(json.dumps(data, separators=(',', ':'))+'\n')
        receipt.write_text(json.dumps(result, indent=2)+'\n')
    else:
        require(data == json.loads(gates.read_bytes()) and result == json.loads(receipt.read_bytes()), 'Deposited records differ')
    print(json.dumps(result, indent=2))
