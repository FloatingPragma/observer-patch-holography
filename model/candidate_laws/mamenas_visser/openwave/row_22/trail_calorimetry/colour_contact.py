"""Reconstruct source-sign branches and test their influence on a polarized material trail."""

import argparse
import json
import math
import random
from fractions import Fraction as F

if __package__:
    from .headline import HERE, contact_bank, edge_angle, edge_run, failure_ledger, levels, multibank, rounded
else:
    from headline import HERE, contact_bank, edge_angle, edge_run, failure_ledger, levels, multibank, rounded


SHOTS = 2**29
SEEDS = (220937, 220973)


def source_branches(shift, dephased):
    words = [(i, (i+shift) % 3) for i in range(3)]
    rays = [[w] for w in words] if dephased else [words]
    result = {}
    for sigma in (1, -1):
        marginal = [[0]*3 for _ in range(3)]
        for ray in rays:
            matrix = [[0]*3 for _ in range(3)]
            for a, b in ray:
                matrix[a][b] += 1
                matrix[b][a] += sigma
            for i in range(3):
                for j in range(3):
                    marginal[i][j] += sum(row[i]*row[j] for row in matrix)
        norm = sum(marginal[i][i] for i in range(3))
        purity = F(sum(x*x for row in marginal for x in row), norm*norm) if norm else None
        result[sigma] = (F(norm, 12), purity)
    assert sum(v[0] for v in result.values()) == 1
    return result


def booking(purity, polarization, forced):
    aa_minus = (1-purity)/2
    host_purity = (1+2*polarization**2)/3
    bb_minus = (1-host_purity)/2
    table = {}
    active_probability = F(0)
    for aa, pa in ((1, 1-aa_minus), (-1, aa_minus)):
        for bb, pb in ((1, 1-bb_minus), (-1, bb_minus)):
            for ab in (1, -1):
                active = ab == -1 if forced else aa + bb - 2*ab > 0
                for moved in (0, 1):
                    p = pa*pb/4
                    table[f'{aa},{bb},{ab},{moved}'] = {'probability': str(p), 'active': active}
                    active_probability += p*active
    assert sum(F(x['probability']) for x in table.values()) == 1
    return active_probability, table


def material(angles, active, polarization, policy, passes, disabled=False):
    done, failures = failure_ledger(angles, policy, passes, active)
    cold = [0.0]*3
    for angle in angles:
        m1, m2 = edge_run(angle, policy, active)[3]
        pops = [1.0, 0.0, 0.0] if disabled else levels((m1**passes).real, (m2**passes).real)
        for j in range(3):
            cold[j] += pops[j]/len(angles)
    if not angles:
        cold[0] = 1.0
    populations = [(1-polarization)/3 + polarization*p for p in cold]
    bank = contact_bank(done, failures, populations)
    work = len(angles)*(populations[1]+2*populations[2]-(1-polarization))
    # Ground and top-level measurements also bound every material outcome on a refusal.
    upper = len(angles)*(1+polarization)
    lower = -len(angles)*(1-polarization)
    return bank, {'completion': done, 'excess_clock_rungs_given_completion': work,
                  'excess_clock_rungs_all_starts_bounds': [done*work+(1-done)*lower, done*work+(1-done)*upper]}


def colour_route(inputs, mutate):
    paths = inputs['paths_including_two_initial_colour_addresses']
    v = inputs['host_vectors']
    angles = {board: [edge_angle(v[a % 12], v[b % 12], inputs['theta']) for a, b in zip(path[1:], path[2:])]
              for board, path in paths.items()}
    sources = {name: source_branches(shift, mixed) for name, shift, mixed in
               [('trace', 0, False), ('cyclic', 1, False), ('cyclic_dephased', 1, True)]}
    result = {'source_cross_sign_and_conditional_purity': {}, 'source_self_comparisons':
              {'AA': {'+': '2/3', '-': '1/3'}, 'BB': {'+': '2/3', '-': '1/3'},
               'sampling': 'independent like-stock copies; cross sign comes from the actual joint colour pair'},
              'offer_laws': {}, 'routes': {}, 'stations': {}}
    act = {}
    for name, rows in sources.items():
        result['source_cross_sign_and_conditional_purity'][name] = {
            str(sign): {'probability': str(p), 'mobile_purity': str(u) if u is not None else None}
            for sign, (p, u) in rows.items()}
        present = {u for p, u in rows.values() if p}
        assert len(present) == 1
        active, tape = booking(present.pop(), F(1, 2), mutate)
        result['offer_laws'][name] = {'active_probability': str(active), 'AA_BB_AB_move': tape}
        act[name] = float(active)
    for board, sequence in angles.items():
        prefixes = []
        for k in range(len(sequence)+1):
            native = {}
            for label, a in (('trace', act['trace']), ('cyclic', act['cyclic'])):
                native[label] = {str(passes): material(sequence[:k], a, 0.5, 'first_arrival', passes)[1]
                                 for passes in (1, 2)}
            native['cyclic_minus_trace_out'] = (native['cyclic']['1']['excess_clock_rungs_given_completion'] -
                                                 native['trace']['1']['excess_clock_rungs_given_completion'])
            prefixes.append(native)
        result['routes'][board] = prefixes
    # Each arm's raw receiver reading assigns zero to route failures, then
    # compares matched first-arrival completions above the same warm host.
    scene = angles['320']
    settings = [('trace_out', act['trace'], 'first_arrival', 1, False),
                ('cyclic_out', act['cyclic'], 'first_arrival', 1, False),
                ('cyclic_partner_cut', act['cyclic'], 'first_arrival', 1, False),
                ('cyclic_dephased', act['cyclic_dephased'], 'first_arrival', 1, False),
                ('cyclic_encounter_skipped', float(booking(F(1, 3), F(1, 2), mutate)[0]), 'first_arrival', 1, False),
                ('trace_turn_on_every_cross_minus', 0.5, 'first_arrival', 1, False),
                ('cyclic_turn_on_every_cross_minus', 0.5, 'first_arrival', 1, False),
                ('cyclic_turn_disabled', act['cyclic'], 'first_arrival', 1, True),
                ('trace_returned', act['trace'], 'first_arrival', 2, False),
                ('cyclic_returned', act['cyclic'], 'first_arrival', 2, False),
                ('trace_slow', act['trace'], 'phase_return', 1, False),
                ('cyclic_slow', act['cyclic'], 'phase_return', 1, False)]
    means = len(SEEDS)*len(settings)
    error = 2*math.sqrt(math.log(2*means/.01)/(2*SHOTS))
    result['sampling'] = {'originals_per_setting': SHOTS, 'simultaneous_99_receiver_rung_error': error,
                          'rungs_to_total_material_work': 2*len(scene)}
    for seed in SEEDS:
        banks = {}
        rng = random.Random(seed)
        for name, a, policy, passes, disabled in settings:
            probabilities, summary = material(scene, a, 0.5, policy, passes, disabled)
            counts = multibank(rng, probabilities, SHOTS)
            mean = sum(float(label.split('_')[2])*value/SHOTS for label, value in counts.items() if label[0] in '+-')
            bank = {'work': summary, 'probabilities': probabilities, 'draws': counts, 'receiver_rung_mean': mean}
            banks[name] = bank
        def difference(x, y):
            value = 2*len(scene)*(banks[x]['receiver_rung_mean']-banks[y]['receiver_rung_mean'])
            allowance = 4*len(scene)*error
            return [value-allowance, value+allowance]
        result['stations'][seed] = {'banks': banks, 'initial_source_difference_99': difference('cyclic_out', 'trace_out'),
                                   'removing_pinned_partner_difference_99': difference('cyclic_partner_cut', 'cyclic_out'),
                                   'returned_colour_difference_99': difference('cyclic_returned', 'trace_returned')}
    difference = result['routes']['320'][-1]['cyclic_minus_trace_out']
    reference = inputs['reference_gap_99_intervals']
    result['phase_calibrated_difference'] = {
        'unit': 'radians per reference service in the declared principal clock-energy convention',
        'exact_fractional_gap_times_each_99_reference_interval': [[difference*lo, difference*hi] for lo, hi in reference],
        'each_station_joint_at_least_98pct': [[result['stations'][seed]['initial_source_difference_99'][0]*lo,
                                             result['stations'][seed]['initial_source_difference_99'][1]*hi]
                                            for seed, (lo, hi) in zip(SEEDS, reference)] if not mutate else None,
    }
    if not mutate:
        if any(row['initial_source_difference_99'][0] <= 0 for row in result['stations'].values()):
            raise ArithmeticError('a receiving station could not resolve the source-colour effect')
        if min(result['routes'][board][-1]['cyclic_minus_trace_out'] for board in paths) <= 0:
            raise ArithmeticError('no difference at a held terminal on at least one carrier')
    return rounded(result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--emit', action='store_true')
    parser.add_argument('--mutate', action='store_true', help='activate every cross-minus independent of the like-stock comparisons')
    args = parser.parse_args()
    result = colour_route(json.loads((HERE/'INPUT.json').read_text()), args.mutate)
    if args.emit:
        print(json.dumps(result, indent=1))
    elif result != json.loads((HERE/'COLOUR_RECEIPT.json').read_text()):
        raise SystemExit('FAIL: the colour-dependent material calorimeter record differs from the native result')
    else:
        print('OW-22 colour encounter, last route difference in clock rungs:',
              result['routes']['320'][-1]['cyclic_minus_trace_out'])
