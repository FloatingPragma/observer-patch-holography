"""Compute the marked trajectory, native calorimeter and complete terminal banks."""

import argparse
import cmath
import json
import math
import random
from functools import cache
from pathlib import Path


HERE = Path(__file__).resolve().parent
TIMEOUT = 32
CHECKPOINTS = 16
RETURN_WINDOW = 0.001
SHOTS = 2**18
CAL_SHOTS = 2**30
SEEDS = (220921, 220957)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def edge_angle(u, v, theta):
    # The generator's sum and cross-product terms are perpendicular.
    sum2 = sum((a+b)**2 for a, b in zip(u, v))
    cross2 = max(0.0, dot(u, u)*dot(v, v) - dot(u, v)**2)
    return theta*math.sqrt(sum2/8 + cross2/16)


def clean_probability(p):
    if not -1e-11 <= p <= 1+1e-11:
        raise ArithmeticError('invalid event weight')
    return max(0.0, min(1.0, p))


def rounded(value):
    if isinstance(value, float):
        return round(value, 13) or 0.0
    if isinstance(value, complex):
        return [rounded(value.real), rounded(value.imag)]
    if isinstance(value, dict):
        return {str(k): rounded(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [rounded(v) for v in value]
    return value


def multibank(rng, probabilities, shots):
    if abs(sum(probabilities.values())-1) > 1e-10:
        raise ArithmeticError('incomplete detector bank')
    weights = [(k, v) for k, v in probabilities.items() if v > 0]
    counts = dict.fromkeys(probabilities, 0)
    remainder, remaining_weight = shots, sum(v for _, v in weights)
    for label, weight in weights[:-1]:
        count = rng.binomialvariate(remainder, clean_probability(weight/remaining_weight)) if remainder else 0
        counts[label] = count
        remainder -= count
        remaining_weight -= weight
    counts[weights[-1][0]] = remainder
    return counts


def levels(first, second):
    # Polarized spin-one stock, averaged over the 60 common proper cell charts.
    cosine = 1/3 + 2*first/3
    cosine_sq = 1/5 + 4*first/15 + 4*(1+second)/15
    return [clean_probability((1+2*cosine+cosine_sq)/4),
            clean_probability((1-cosine_sq)/2), clean_probability((1-2*cosine+cosine_sq)/4)]


@cache
def edge_run(angle, policy, active=0.5):
    exponential = cmath.exp(1j*angle)
    if policy == 'first_arrival':
        done = 1-2**-TIMEOUT
        moments = []
        for h in (1, 2):
            z = (1-active+active*exponential**h)/2
            moments.append(sum(z**t for t in range(1, TIMEOUT+1))/done)
        return done, 2**-TIMEOUT, 0, moments, ()
    if policy != 'phase_return':
        raise ValueError(policy)
    counts = []
    for n in range(1, 200001):
        if 1-math.cos(n*angle) < RETURN_WINDOW:
            counts.append(n)
            if len(counts) == CHECKPOINTS:
                break
    if len(counts) != CHECKPOINTS:
        raise ArithmeticError('unresolved phase-return window')
    phase_clock = math.log1p(-(1-active)**TIMEOUT)
    weights = [math.exp(n*phase_clock)/2**(j+1) for j, n in enumerate(counts)]
    done = sum(weights)
    exhausted = math.exp(counts[-1]*phase_clock)/2**CHECKPOINTS
    timeouts = 1-done-exhausted
    moments = [sum(p*cmath.exp(1j*h*n*angle) for p, n in zip(weights, counts))/done for h in (1, 2)]
    return done, timeouts, exhausted, moments, counts


def terminal_levels(angles, policy, passes, arm):
    if not angles:
        return [1, 0, 0]
    if arm in ('neither', 'pin_only', 'disabled_turn'):
        return [1, 0, 0]
    if arm == 'toggle_on_move':
        return [0, 1, 0] if passes == 1 else [1, 0, 0]
    total = [0.0]*3
    for a in angles:
        moments = edge_run(a, policy)[3]
        populations = levels((moments[0]**passes).real, (moments[1]**passes).real)
        for k, p in enumerate(populations):
            total[k] += p/len(angles)
    return total


def failure_ledger(angles, policy, passes, active=0.5):
    alive = 1.0
    failures = {}
    steps = angles if passes == 1 else angles + list(reversed(angles))
    for i, a in enumerate(steps, 1):
        p, timed_out, exhausted = edge_run(a, policy, active)[:3]
        failures[f'offer_timeout_{i}'] = alive*timed_out
        failures[f'wrong_address_at_last_checkpoint_{i}'] = alive*exhausted
        alive *= p
    if abs(alive+sum(failures.values())-1) > 1e-11:
        raise ArithmeticError('lost a transport disposition')
    return alive, failures


def contact_bank(done, failures, weights):
    law = dict(failures)
    for sign in '+-':
        for source in range(4):
            for receiver in range(4):
                p = 0
                if sign == '+' and source == receiver == 0:
                    p = weights[0]
                elif sorted((source, receiver)) in ([0, 1], [0, 2]):
                    p = weights[max(source, receiver)]/4
                law[f'{sign}_{source}_{receiver}'] = done*p
    return law


def detector(angles, policy, passes, arm):
    done, failures = failure_ledger(angles, policy, passes)
    weights = terminal_levels(angles, policy, passes, arm)
    law = contact_bank(done, failures, weights)
    received = sum(float(k.split('_')[2])*p for k, p in law.items() if k[0] in '+-')
    recovered = len(angles)*(weights[1]+2*weights[2])
    if abs(2*len(angles)*received - done*recovered) > 1e-10:
        raise ArithmeticError('the terminal cold receiver missed the donor work')
    # No more than the top (second) rung on any of the d travelled stocks,
    # including the currently contested stock if a timed-out passage changed it.
    return law, {'route_completion': done, 'successful_mean_material_work': recovered,
                 'receiver_work_per_original': len(angles)*received,
                 'material_work_per_original_bounds': [done*recovered, done*recovered+2*len(angles)*(1-done)]}


def calibrate(angles):
    calibrations = {}
    number = 2*len(angles)*CHECKPOINTS
    width = 1.5*math.sqrt(2*math.log(2*number/0.01)/CAL_SHOTS)
    for lab in SEEDS:
        rng = random.Random(lab+1)
        banks = {}
        for a in angles:
            readings = []
            for n in edge_run(a, 'phase_return')[4]:
                p = levels(math.cos(n*a), math.cos(2*n*a))
                bank = multibank(rng, dict(zip(('plus', 'zero', 'minus'), p)), CAL_SHOTS)
                deficit = 1.5*(bank['zero']+2*bank['minus'])/CAL_SHOTS
                readings.append({'counted_active_turns': n, 'spin_counts': bank,
                                 'angle_deficit_99_upper': min(2, deficit+width)})
            banks[f'{a:.12f}'] = readings
        calibrations[lab] = banks
    return {'shots': CAL_SHOTS, 'simultaneous_99_deficit_half_width': width, 'stations': calibrations}


def compute(inputs, altered):
    vectors = inputs['host_vectors']
    routes = inputs['paths_including_two_initial_colour_addresses']
    edge_classes = {}
    paths = {}
    for cells, route in routes.items():
        angles = []
        for a, b in zip(route[1:], route[2:]):
            angle = edge_angle(vectors[a % 12], vectors[b % 12], inputs['theta'])
            # Same carrier angle at symmetry-related endpoints. Keep the
            # unrounded representative and validate the class on the source.
            key = f'{angle:.12f}'
            angles.append(edge_classes.setdefault(key, angle))
        paths[cells] = angles
    checked = sorted(edge_classes.values())
    result = {'unit': 'one commissioned sector-zero principal clock gap',
              'reference_gap_radians_and_station_intervals': [inputs['reference_gap_radians'], inputs['reference_gap_99_intervals']],
              'phase_return_calibration': calibrate(checked), 'carriers': {}, 'long_path_banks': {}}
    arm = 'toggle_on_move' if altered else 'trace'
    for cells, angles in paths.items():
        rows = []
        for k in range(len(angles)+1):
            used = angles[:k]
            row = {'inter_charge_distance': k+1}
            for label, policy, passes in [('out', 'first_arrival', 1), ('returned', 'first_arrival', 2),
                                          ('slow', 'phase_return', 1)]:
                _, row[label] = detector(used, policy, passes, arm)
            rows.append(row)
        result['carriers'][cells] = {'prefixes': rows, 'active_angles': angles}
    longest = paths['320']
    settings = [('out_'+label, 'first_arrival', 1, arm if label == 'trace' else label)
                for label in ('trace', 'cyclic', 'single_tag', 'pin_only', 'neither', 'disabled_turn', 'toggle_on_move')]
    settings.extend([('returned_native', 'first_arrival', 2, arm), ('returned_toggle', 'first_arrival', 2, 'toggle_on_move'),
                     ('phase_return_native', 'phase_return', 1, arm)])
    for lab in SEEDS:
        rng = random.Random(lab)
        banks = {}
        for label, policy, passes, which in settings:
            law, obs = detector(longest, policy, passes, which)
            banks[label] = {'probabilities': law, 'draws': multibank(rng, law, SHOTS), 'summary': obs}
        result['long_path_banks'][lab] = banks
    # The complete frozen terminal comparisons have < 10,000 primitive cells.
    count = sum(len(b['draws']) for banks in result['long_path_banks'].values() for b in banks.values())
    result['terminal_sampling'] = {'shots_per_bank': SHOTS, 'compared_cells': count,
                                   'simultaneous_99_frequency_half_width': math.sqrt(math.log(2*count/.01)/(2*SHOTS))}
    # A separate delivery does not move at all. Its first addressed cold host
    # nevertheless experiences all 32 booked turns and has a terminal level law.
    angle = longest[0]
    m = [((1+cmath.exp(1j*h*angle))/2)**TIMEOUT for h in (1, 2)]
    result['fresh_stock_control'] = {'route_completion': 0, 'first_edge_timeout': 1,
                                     'addressed_host_levels_on_timeout': levels(m[0].real, m[1].real)}
    return rounded(result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--emit', action='store_true')
    parser.add_argument('--mutate', action='store_true', help='replace native heating with a crossing-conditioned level toggle')
    args = parser.parse_args()
    result = compute(json.loads((HERE/'INPUT.json').read_text()), args.mutate)
    if args.emit:
        print(json.dumps(result, indent=1))
    elif result != json.loads((HERE/'RECEIPT.json').read_text()):
        raise SystemExit('FAIL: native colour-source heat, return or control differs from the receipt')
    else:
        far = result['carriers']['320']['prefixes'][-1]
        print('OW-22 measured trail work, in clock rungs at the last prepared separation:',
              {k: far[k]['successful_mean_material_work'] for k in ('out', 'returned', 'slow')})
