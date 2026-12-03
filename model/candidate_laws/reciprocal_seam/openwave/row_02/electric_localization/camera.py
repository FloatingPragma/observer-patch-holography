"""Read charged one-load births, later contacts and sink sensitivity from released LDC cameras."""
import argparse
import json
import subprocess
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from pathlib import Path

PIN = '161baf823dbdb809627b254cf5c2020964460dc2'
CHARGE = (0, 1, 1, 1, 0, -3, -3)
LOAD = (0, 1, 1, 1, 1, 1, 2)
VACANT, UPPER, LOWER, DOUBLE = 0, 4, 5, 6


@cache
def kernel(op, a, b, flux=0):
    lines = subprocess.check_output([BINARY, op, str(a), str(b), str(flux)]).splitlines()
    outputs = tuple(json.loads(line) for line in lines)
    assert all(x['candidate'] == PIN and x['operation'] == op and x['input'] == [a,b] for x in outputs)
    assert sum(Fraction(x['amplitude_halves'], 2) ** 2 for x in outputs) == 1
    assert all(x['outward_flux_thirds'][0] == -x['outward_flux_thirds'][1] for x in outputs)
    return outputs


def options(n, q):
    possible = [s for s in range(7) if (LOAD[s], CHARGE[s]) == (n, q)]
    assert possible, (n, q)
    return possible


def contacts(row):
    return [(rank, slot) for slot, (rank, word) in enumerate(zip(row[7], row[6])) if word >> 4 != 3]


def end_load(row):
    last = max(contacts(row), default=None)
    if last is None:
        return None
    word = row[6][last[1]]
    return 1 if word >> 4 == 1 else word & 3


def compare(row, slot, peer):
    back = row[5][slot]
    assert peer[4][back] == row[0] and peer[5][back] == slot
    rank, m = row[7][slot], row[6][slot]
    assert peer[7][back] == rank and peer[6][back] == ((m & 240) | ((m & 3) << 2) | ((m >> 2) & 3))
    outward = row[8][slot]
    assert outward == -peer[8][back], (row[0], peer[0], outward)
    return back


def run(name):
    raw = (DATA / (name + '.json')).read_bytes()
    manifest = json.loads((DATA / 'manifest.json').read_text())
    digest = sha256(raw).hexdigest()
    assert digest == manifest['cameras'][name]['sha256']
    camera = json.loads(raw)
    nodes = {x[0]:x for x in camera['nodes']}
    assert len(nodes) == manifest['cameras'][name]['owners']
    out = Counter()
    exchange_witness = []
    for a, row in nodes.items():
        for rank, slot in contacts(row):
            if row[6][slot] >> 4 != 1:
                continue
            b = row[4][slot]
            if b is None:
                out['unpaired_strict_rows'] += 1
                continue
            if b < a:
                continue
            partner = nodes[b]
            back = compare(row, slot, partner)
            if any(end[4][g] is None for end in (row, partner) for _,g in contacts(end)):
                out['unwitnessed_incident_births'] += 1
                continue

            words = row[6][slot], partner[6][back]
            assert set(words) == {18, 24}
            a_stock, b_stock = (DOUBLE, VACANT) if words[0] == 18 else (VACANT, DOUBLE)
            assert [CHARGE[a_stock], CHARGE[b_stock]] == [row[8][5], partner[8][5]]
            flux = row[8][slot]
            matching = [x for x in kernel('repair', a_stock, b_stock)
                        if x['outward_change_thirds'] == flux and
                        [CHARGE[s] for s in x['output']] == [row[8][6], partner[8][6]]]
            assert len(matching) == 2 and {x['coin'] for x in matching} == {0,1}
            assert sum(Fraction(x['amplitude_halves'], 2) ** 2 for x in matching) == Fraction(1,2)
            assert [end_load(row), end_load(partner)] == [1, 1]
            assert all(x['output'] == matching[0]['output'] for x in matching)
            assert sorted(matching[0]['output']) == [UPPER, LOWER]
            for op in ('exchange','withhold'):
                assert all(LOWER not in t['output'] for t in kernel(op, a_stock, b_stock))

            charged, charged_birth_slot = (row,slot) if matching[0]['output'][0] == LOWER else (partner,back)
            out['complete_births'] += 1
            test = {'birth':[a,b], 'birth_rank':rank, 'charge_owner':charged[0],
                    'initial_load_and_charge':[charged[6][charged_birth_slot] & 3, charged[8][5]],
                    'settled_load_and_charge':[end_load(charged), charged[8][6]],
                    'original_birth_outward_flux':charged[8][charged_birth_slot], 'quiet':[]}
            out['charged_at_former_vacancy' if charged[8][5] == 0 else 'charged_at_former_double'] += 1
            for quiet_rank, seek in sorted(contacts(charged)):
                if quiet_rank <= rank:
                    continue
                target = nodes[charged[4][seek]]
                compare(charged, seek, target)
                word = charged[6][seek]
                assert word >> 4 == 0 and word & 3 == 1 and charged[8][seek] == 0
                previous_birth = any(r < quiet_rank and target[6][g] >> 4 == 1 for r,g in contacts(target))
                target_charge = target[8][6 if previous_birth else 5]
                for stock in options((word >> 2) & 3, target_charge):
                    hit, = kernel('repair', LOWER, stock)
                    assert hit['output'] == [LOWER, stock] and hit['outward_change_thirds'] == 0
                out['later_reciprocal_quiet_contacts'] += 1
                test['quiet'].append([quiet_rank, target[0]])
                if target_charge == 0 and (word >> 2) & 3 == 0:
                    out['later_vacant_quiet_peers'] += 1
                    control, = kernel('exchange',LOWER,VACANT)
                    assert control['output'] == [VACANT,LOWER] and control['outward_flux_thirds'] == [3,-3]
            out['witnessed_later_births'] += bool(test['quiet'])
            booked = charged[8][7]
            if booked == -128 or booked == charged_birth_slot:
                continue
            new_id = charged[4][booked]
            receiver = nodes[new_id]
            if end_load(receiver) != 0 or receiver[8][6] != 0:
                continue
            reverse = compare(charged, booked, receiver)
            assert receiver[8][7] == reverse
            prior = charged[8][booked]
            arrived, = kernel('exchange', LOWER,VACANT,prior)
            returned, = kernel('exchange', VACANT,LOWER,arrived['outward_flux_thirds'][0])
            assert arrived['outward_flux_thirds'] == [charged[8][3],receiver[8][3]]
            assert returned['outward_flux_thirds'] == [charged[8][4],receiver[8][4]] == [prior,-prior]
            exchange_witness.append({**test,'booked_receiver':new_id,'source_outbound_return':[charged[8][3],charged[8][4]]})
            out['booked_vacant_receivers'] += 1
    return {'camera':name,'camera_sha256':digest, 'camera_owners':len(nodes), 'counts':out,
            'matched_booked_examples':exchange_witness}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ldc', type=Path, help='current Large Defect Collider checkout')
    parser.add_argument('binary', type=Path, help='rebuilt lss executable')
    args = parser.parse_args()
    DATA = args.ldc / 'docs/LSS/data/player-electric'
    BINARY = args.binary.resolve()
    print(json.dumps({
         'kernel_sha256':sha256((args.ldc / 'src/electric.rs').read_bytes()).hexdigest(),
         'candidate':PIN,
         'runs':[run(name) for name in ('face','row9','birth-level2')],
         'inference':'Joint charge and load select an occupied weak-lower response. Later native contacts preserve it; the assigned booked comparison can move it and return it.',
    },indent=2))
