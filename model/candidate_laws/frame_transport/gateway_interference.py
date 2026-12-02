"""Replay native charged-port records on all elementary circuits of the three federations."""
import argparse
from fractions import Fraction
import json
from math import ceil
from pathlib import Path

import numpy as np

from . import gateway_release, law
from .gateway_release_bound import event_ports
from .gateway_flux import Loops, apparatus
from .gateway_meter import Meter, TRIALS, check, decode, decode_counts, templates


RECEIPT = Path(__file__).with_name('gateway_phase_records.json')


def _read_faces(meter, loops, species, added):
    return np.array([meter.settings(species, walk, added) for walk in loops.walks])


def _assign(loops, values):
    return dict(zip(loops.gates, values, strict=True))


def _compare(outputs, expected, species):
    table = templates(species)
    residues = np.asarray(expected) % len(table)
    active = table[residues]
    check(outputs, np.stack((active, 1 - active), axis=-1), 'incorrect labelled port distribution')
    if not np.array_equal(decode(species, outputs[:, :, 0]), residues):
        raise ArithmeticError('port reports decoded a different loop phase')


def _twist_screen(meter, loops):
    """Scan every allowed twist on the first gateway of each face, in both directions."""
    for walk, base in zip(loops.walks, loops.offset, strict=True):
        u, v = walk[:2]
        for species in law.FRAMED:
            period = len(templates(species))
            for path, direction in ((walk, 1), (walk[::-1], -1)):
                readings = []
                for shift in range(law.MOD):
                    field = {(min(u, v), max(u, v)): shift if u < v else -shift}
                    readings.append(meter.settings(species, path, field))
                _compare(np.array(readings), direction*(base + np.arange(law.MOD)), species)
                if period == 10:
                    check(readings[:10], readings[10:], 'charge +2 distinguished a half-turn twist')


def _flat_control(loops, meter):
    target = np.zeros(len(loops.faces), dtype=int)
    target[0] = loops.offset.sum() % law.MOD
    correction = loops.solve(target)
    if not np.array_equal((loops.offset + loops.incidence @ correction) % law.MOD, target):
        raise ArithmeticError('the proposed flattening law misses the target')
    for species in law.FRAMED:
        _compare(_read_faces(meter, loops, species, _assign(loops, correction)), target, species)
    return int(target[0])


def _sharp_twist(meter, loops):
    walk, base = loops.walks[0], int(loops.offset[0])
    bypass, tri = apparatus(walk)
    calibration = -base * pow(law.LINK_FLUX, -1, law.MOD) % law.MOD
    path = tri[:-1] * calibration + walk
    u, v = walk[:2]
    field = {(min(u, v), max(u, v)): 10}
    for species in law.FRAMED:
        check(meter.ports(species, path, bypass, {}), [0, 1], 'unperturbed sharp control')
        expected = [0, 1] if species == law.A else [1, 0]
        check(meter.ports(species, path, bypass, field), expected, 'single-shot half-turn test')
    return {'active': walk[0], 'bypass': bypass, 'twisted_gateway': [u, v],
            'internal_calibration_circuits': calibration, 'addressed_pulses': len(path) + 1}


def run(level):
    loops = Loops(level)
    meter = Meter(loops)
    _twist_screen(meter, loops)
    indices = np.arange(len(loops.gates))
    changed = (7*indices**2 + 3*indices + 1) % law.MOD
    table = _assign(loops, changed)
    expected = (loops.offset + loops.incidence @ changed) % law.MOD
    chart = {(u, v): (v*v + 7*v - u*u - 7*u) % law.MOD for u, v in loops.car.seams}
    for species in law.FRAMED:
        baseline = _read_faces(meter, loops, species, {})
        _compare(baseline, loops.offset, species)
        check(_read_faces(meter, loops, species, chart), baseline, 'local rephasing changes a port report')
        data = _read_faces(meter, loops, species, table)
        _compare(data, expected, species)
        if species == law.B:
            # Synthetic nearest counts exercise the count decoder. The finite-sample guarantee below
            # covers arbitrary experimental counts including incorrect or inconsistent outcomes.
            counts = np.rint(TRIALS*data[:, :, 0]).astype(int)
            solved = decode_counts(loops, counts)
            loops.lift_gauge(changed - solved)
    residuals = {route: _flat_control(geometry, meter) for route, geometry in
                 [('first', loops), ('last', Loops(level, 'last')), ('tree', Loops(level, 'tree'))]}
    faces = len(loops.faces)
    # 4F exp(-2N/900), using exp(x) >= (1 + x/1024)^1024 for an upper bound in integers.
    error_ppb = ceil(4*faces*10**9 / (1 + Fraction(2*TRIALS, 900*1024))**1024)
    if error_ppb >= 10**7:
        raise ArithmeticError('finite-count error exceeds the one-percent gate')
    return {'cells': loops.car.cells, 'gateways': len(loops.gates), 'independent_phases': faces - 1,
            'published_loop_residues': loops.offset.tolist(), 'sphere_residue_by_route': residuals,
            'sharp_half_turn_test': _sharp_twist(meter, loops), 'passive_half_turn_test': gateway_release.summary(loops),
            'finite_count': {'fresh_probes': 2*faces*TRIALS, 'trials_per_setting': TRIALS,
                             'addressed_pulses': TRIALS * sum(2*(len(w)+1)+3 for w in loops.walks),
                             'whole_federation_error_ppb': error_ppb}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--record', type=Path, help='write the replay to a fresh file')
    group.add_argument('--ports', type=int, choices=range(3), help='print each published route and labelled probabilities')
    group.add_argument('--free-ports', type=int, choices=range(3), help='print all port probabilities after free release')
    group.add_argument('--passive-test', type=int, choices=range(3), help='print the exposure-20 hit event and decision threshold')
    args = parser.parse_args()
    if args.passive_test is not None:
        loops = Loops(args.passive_test)
        result = gateway_release.summary(loops)['certified_free_readings'][-1]['binary_test']
        archived = json.loads(RECEIPT.read_text(encoding='utf-8'))[args.passive_test]
        if result != archived['passive_half_turn_test']['certified_free_readings'][-1]['binary_test']:
            raise SystemExit('passive decision rule differs from the stored detector event')
        start, end = loops.walks[0][:2]
        print(json.dumps({'cells': loops.car.cells, 'charge': law.B.load, 'initial_port': start,
                          'twisted_gateway': [start, end], 'twist_in_twentieths': 10, 'exposure': 20,
                          **result, 'event_ports': event_ports(result)}))
        return
    if args.free_ports is not None:
        _, records = gateway_release.releases(Loops(args.free_ports))
        for species, pair in records.items():
            for i, t in enumerate((1, 5, 20)):
                print(json.dumps({'species': species, 'exposure': t, 'published': pair[0,i].tolist(),
                                  'twisted': pair[1,i].tolist()}, allow_nan=False))
        return
    if args.ports is not None:
        loops = Loops(args.ports)
        meter = Meter(loops)
        for face, path in zip(loops.faces, loops.walks, strict=True):
            bypass, triangle = apparatus(path)
            print(json.dumps({'cells': face, 'walk': path, 'calibration': triangle, 'ports': [path[0], bypass],
                              'plain_and_calibrated': {s.name: meter.settings(s, path, {}).round(12).tolist()
                                                       for s in law.FRAMED}}, allow_nan=False))
        return
    payload = json.dumps([run(i) for i in range(3)], indent=2, allow_nan=False) + '\n'
    if args.record:
        with args.record.open('x', encoding='utf-8', newline='\n') as stream:
            stream.write(payload)
    elif RECEIPT.read_text(encoding='utf-8') != payload:
        raise SystemExit('gateway phase receipt differs from the native replay')
    else:
        print('Verified the charged gateway readings and sphere constraints on 20, 80 and 320 cells.')


if __name__ == '__main__':
    main()
