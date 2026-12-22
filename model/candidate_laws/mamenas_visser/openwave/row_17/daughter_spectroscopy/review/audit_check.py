"""Independent nuclear record audit. Imports only the Python standard library."""

import argparse
import cmath
import hashlib
import itertools
import json
import math
from fractions import Fraction as F
from pathlib import Path


def close(x, y, name, atol=2e-11):
    if abs(x-y) > atol:
        raise ValueError(f'{name}: observed {x}, predicted {y}')


def require(truth, name):
    if not truth:
        raise ValueError(name)


def exact_formation(n, original_wave=False):
    # On a symmetric colour assignment the all-positive instrument sends each
    # pair of swapped occupation words to their average. Iterate disjoint
    # two-element orbits directly and count lost squared norm at each offer.
    support = list(itertools.combinations(range(12), n))
    index = {s: i for i, s in enumerate(support)}
    coeff = [0]*len(support)
    if original_wave:
        for d, i, j in itertools.product(range(6), range(2), range(2)):
            sites = tuple(sorted((2*d+i, 2*((d+2) % 6)+j)))
            coeff[index[sites]] += (-1)**d
        cycles = 1
    else:
        coeff[index[tuple(range(0, 2*n, 2))]] = 1
        cycles = 3
    den = sum(c*c for c in coeff)
    losses = []
    for _ in range(cycles):
        for a in (*range(1, 12, 2), *range(0, 12, 2)):
            b = (a+1) % 12
            updated = [2*c for c in coeff]
            for i, sites in enumerate(support):
                if a in sites and b not in sites:
                    mate = tuple(sorted((set(sites)-{a}) | {b}))
                    j = index[mate]
                    updated[i] = updated[j] = coeff[i]+coeff[j]
            old = F(sum(c*c for c in coeff), den)
            den *= 4
            coeff = updated
            losses.append(old-F(sum(c*c for c in coeff), den))
    wanted = tuple(sorted(k % 12 for k in range(2-n, 2)))
    admit = F(coeff[index[wanted]]**2, den)
    other_compact = sum(F(c*c, den) for k, c in zip(support, coeff)
                        if k != wanted and len({s//2 for s in k}) == 1)
    rest = 1-admit-sum(losses)-other_compact
    return losses, (admit, other_compact, rest)


def geometry():
    # Three labelled vectors of the pinned, zero-Q native icosahedron. Rodrigues
    # gives the (0,1) service relative to the independently ordered (1,5) modes.
    phi = (1+math.sqrt(5))/2
    x0, x1, x5 = (0, 1, phi), (1, phi, 0), (phi, 0, 1)
    def axis(a, b):
        cross = [a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3] for j in range(3)]
        z = [math.pi/5*(math.sqrt(2)*(a[j]+b[j])/4+cross[j]/4) for j in range(3)]
        length = math.hypot(*z)
        return [v/length for v in z], length
    u, angle = axis(x0, x1)
    n, gap = axis(x1, x5)
    cosine = sum(i*j for i, j in zip(u, n))
    beta = (1-math.cos(angle))*(1-cosine*cosine)
    # The positive-eigenphase circular vector is the cold reference because
    # the real native turn is by minus the axis angle. Its conjugate is hot.
    def cross(a, b):
        return tuple(a[(j+1)%3]*b[(j+2)%3] - a[(j+2)%3]*b[(j+1)%3] for j in range(3))
    ref_x = (n[1], -n[0], 0)
    ref_x = tuple(v/math.hypot(*ref_x) for v in ref_x)
    ref_y = cross(n, ref_x)
    cold = tuple((x+1j*y)/math.sqrt(2) for x, y in zip(ref_x, ref_y))
    rays = [cold, n, tuple(z.conjugate() for z in cold)]
    images = []
    for ray in rays:
        moment = sum(a*z for a, z in zip(u, ray))
        images.append([math.cos(angle)*v-math.sin(angle)*w+(1-math.cos(angle))*t*moment
                       for v, w, t in zip(ray, cross(u, ray), u)])
    frame = [[sum(z.conjugate()*v for z, v in zip(ray, img)) for img in images] for ray in rays]
    return gap, beta, frame


def four_port_bins(turn, joined, mixture, parked):
    # Enumerate four physical stock labels and both public signs. Sum the two
    # swapped placements at amplitude level before taking the record norm.
    identity = [[int(i == j) for j in range(3)] for i in range(3)]
    def local_paths(odd_idle):
        return [('+', 1, identity), ('-', odd_idle, identity),
                ('-', 1-odd_idle, identity if parked else turn)]
    paths_a = local_paths(1/16 if joined else 0)
    paths_b = local_paths(0)
    placed = [(1, 2, 0, 0), (2, 1, 0, 0)] if joined else [(1, 0, 2, 0), (2, 0, 1, 0)]
    output = {a+b: [0.0]*81 for a, b in itertools.product('+-', repeat=2)}
    def amplitude(matrix, sign, i, j, a, b):
        other = matrix[i][b]*matrix[j][a]
        return (matrix[i][a]*matrix[j][b]+(other if sign == '+' else -other))/2
    for (s, ws, a), (t, wt, b) in itertools.product(paths_a, paths_b):
        if ws*wt == 0:
            continue
        for k, (i, j, h, l) in enumerate(itertools.product(range(3), repeat=4)):
            contributions = [amplitude(a, s, i, j, x, y)*amplitude(b, t, h, l, z, w)
                             for x, y, z, w in placed]
            weight = sum(abs(z)**2 for z in contributions) if mixture else abs(sum(contributions))**2
            output[s+t][k] += ws*wt*weight/2
    return output


def signed_emit_table(weak):
    predicted = {}
    for s, h, j, k in itertools.product('+-', range(3), range(3), range(3)):
        val = F(0)
        if h and (j, k) in ((3-h, 0), (0, 3-h)):
            if s == '-':
                val = (1-weak**2)/8
            else:
                amplitude = 1+weak if j else 1-weak
                val = amplitude**2/8
        predicted[f'{s}{h}{j}{k}'] = val
    return predicted


def audit(records, thresholds, weakened):
    gap, beta, turn = geometry()
    require(records['source_pin'] == '6bf94c39e82f255cdcab6e01a8593a3ba70c69d3', 'source identity')
    for j, g in enumerate(records['clock_phase_radians_per_commissioned_contact']):
        close(g, j*gap, 'calibrated clock gap')
    for name in ('joined_phase', 'separated_phase'):
        close(records['ramsey_predictions'][name], 3*gap, 'unperturbed Ramsey read')
    for daughter, row in records['ramsey_predictions']['daughter_selected_quadratures_and_unconditional_weight'].items():
        expected = cmath.exp(1j*(3-int(daughter))*gap)/4
        close(complex(row[0], row[1]), expected, 'daughter-resolved clock amplitude')
        close(row[2], .25, 'unconditional daughter clock weight')
    parent = records['formation']
    loss, bins = exact_formation(2, True)
    require(loss == list(map(F, parent['first_negative_in_schedule'])), 'original refusal bank')
    require(tuple(map(F, parent['terminal_dimer0_other_compact_other_live'])) == bins, 'original final dispositions')
    require(bins[0] == F(1, 384) and bins[0]*(1-F(1, 2)**8) == F(parent['emission_and_admission_by_visit_8_per_original_start']), 'original coincidence')
    for name, weak in [('sharp', F(1, 2) if weakened else F(0)), ('weak', F(1, 2))]:
        table = signed_emit_table(weak)
        for outcome, value in table.items():
            close(records['emitted_joint_records'][name][outcome], value, name+' '+outcome)
    for name, q in [('sharp', F(1, 2)), ('weak', F(1, 4)), ('fresh_delivery', F(0))]:
        a = records['absorbing_readout'][name]
        require(list(map(F, a['first_12_emission_bins'])) == [q*(1-q)**j for j in range(12)], 'first-hit renewal')
        require(F(a['still_waiting_after_12']) == (1-q)**12, 'censored survival')
        close(F(a['next_visit_recapture_if_reinserted']), q, 'back transfer')
        for j, p in enumerate(a['direct_survivor_density_trace_at_1_to_12'], 1):
            close(p, float((1-q)**j), 'surviving direct trajectory')
    pulse = records['reacting_pair_and_fragments']
    for name, expected in [('joined', 3), ('split', 3+beta/2), ('dephased_joined', 3-15*beta/32),
                           ('dephased_split', 3+beta/2), ('turn_disabled_joined', 3), ('turn_disabled_split', 3)]:
        close(pulse[name]['mean_gap_quanta'], expected, name+' pulse mean')
        grouped = [0.0]*9
        predicted_joint = four_port_bins(turn, name.endswith('joined'),
                                         name.startswith('dephased'), name.startswith('turn_disabled'))
        for signs, signed in pulse[name]['two_signs_and_four_levels'].items():
            for word, p, pred in zip(itertools.product(range(3), repeat=4), signed, predicted_joint[signs], strict=True):
                close(p, pred, name+' '+signs+' '+str(word))
                grouped[sum(word)] += p
        for p, q in zip(grouped, pulse[name]['total_gap_quanta_0_to_8']):
            close(p, q, 'signed pulse marginal')
    for size, row in records['formed_inventory_curve'].items():
        n = int(size)
        loss, (admit, other, residual) = exact_formation(n)
        require(loss == list(map(F, row['formation']['first_refusal_in_order'])), 'inventory refusals')
        require((admit, other+residual) == (F(row['formation']['admission']), F(row['formation']['other_survivors'])),
                'inventory acceptance')
        for num, colors in row['upper_tag_inventories'].items():
            u = int(num)
            for layout, extra in [('joined', 0), ('split', beta*(1-u/n))]:
                close(colors['same_calendar_pulse'][layout]['mean_quanta'], n+u+extra, f'{n},{u} {layout} response')
            daughter = {}
            if u < n:
                daughter[f'daughter_upper_{u}__emitted_1'] = F(n-u, 2*n)
            if u:
                daughter[f'daughter_upper_{u-1}__emitted_2'] = F(u, 2*n)
            obs = colors['one_contact_daughter_and_emission']
            require(obs.keys() == daughter.keys(), 'daughter labels')
            for key in daughter:
                close(obs[key], daughter[key], 'daughter energy and frequency')
    shots = records['sample']['shots_per_setting']
    zero_four = {}
    for size, key in [(1024, 'simultaneous_99pct_Hoeffding_absolute_half_width'),
                      (2048, 'all_archived_bins_and_bounded_means_99pct_half_width_unit_range')]:
        eps = math.sqrt(math.log(2*size/.01)/(2*shots))
        close(records['sample'][key], eps, 'simultaneous 99% radius')
    eps = records['sample']['simultaneous_99pct_Hoeffding_absolute_half_width']
    def verify_clock(data, phase, weight):
        for k, group in enumerate(data['xy_counts']):
            require(sum(group) == shots, 'Ramsey original-start denominator')
            component = weight*(math.cos(phase), math.sin(phase))[k]
            close((group[0]-group[1])/shots, component, 'clock quadrature', 2*eps)
            close(group[2]/shots, 1-weight, 'unselected clock starts', eps)
        low, high = data['phase_interval']
        require(low <= phase <= high, 'Ramsey reference interval')
    for seed, bank in records['sample']['seeded_draws'].items():
        require(sum(bank['original_formation_bins']) == shots and sum(bank['original_arrivals_low_high_other_at_8']) == shots,
                'a launch was dropped')
        for j in (1, 2):
            verify_clock(bank['independent_clock_commissioning'][str(j)], j*gap, 1)
            verify_clock(bank['daughter_conditioned_emitted_spectra'][str(j)], (3-j)*gap, .25)
        for layout in ('unperturbed_parent', 'unperturbed_fragments_same_calendar'):
            verify_clock(bank[layout], 3*gap, 1)
        low, high = bank['joint_minus_fragment_phase_interval']
        require(low <= 0 <= high, 'unperturbed comparison uncertainty')
        for n, study in bank['additional_compact_inventory_draws'].items():
            require(sum(study['original_launch_formation_bins']) == shots, 'inventory start denominator')
            if n == '4':
                zero_four[seed] = study['original_launch_formation_bins'][-2]
        for name, q in [('sharp', F(1, 2)), ('weak', F(1, 4))]:
            analytic = sum(float(q*(1-q)**(t-1))*cmath.exp(1j*t*gap) for t in range(1, 13))
            clock = bank['continued_emitter_and_clock'][name]['clock_at_first_emission_by_12']
            x, y = [(row[0]-row[1])/shots for row in clock['xy_counts']]
            close(abs(analytic-complex(x, y)), 0, 'clock at observed product', atol=0.01)
            fitted, resolution = clock['complex_residual_and_simultaneous_allowance']
            require(fitted <= resolution, 'unreported mismatch on clock fit')
        lower, upper = bank['simultaneous_response_interval']
        require(lower <= beta/2 <= upper and lower > 0, 'pulse measurement range')
    require(not any(zero_four.values()), 'four-mark unconditional aperture')
    # AME2020 unrounded reaction-energy table, S(n) and S(p) values and
    # standard uncertainties in keV, converted independently to MeV here.
    kev = {'2H_Sn': (2224.5662, .0004), '3H_Sn': (6257.2301, .0004),
           '3He_Sp': (5493.4751, .0001), '4He_Sp': (19813.8661, .0002),
           '4He_Sn': (20577.6211, .0005)}
    require(thresholds['unrounded_release_sha256'] ==
            '78765c7b3f3c991ce2b6ff3b5c086a135aad1807d07819f806ab9a9150a4c2c7', 'AME2020 source')
    trial = records['AME2020_connected_pulse_trial']
    anchor, spread = (x/1000 for x in kev['2H_Sn'])
    for name, (mev, uncertainty) in thresholds['MeV_value_and_standard_uncertainty'].items():
        value, sd = (x/1000 for x in kev[name])
        close(mev, value, name+' reference')
        close(uncertainty, sd, name+' precision')
        if name != '2H_Sn':
            held = trial['held_thresholds_against_any_composition'][name]
            close(held['minimum_deficit_MeV'], value-2*anchor, name+' universal minimum error')
            close(held['absolute_sum_of_reference_standard_uncertainties_MeV'],
                  sd+2*spread, name+' uncertainty')
    require(set(kev) == thresholds['MeV_value_and_standard_uncertainty'].keys(), 'five physical references retained')
    for n, compositions in trial['all_inventory_forecasts_MeV'].items():
        for u, prediction in compositions.items():
            close(prediction, 2*anchor*(1-int(u)/int(n)), 'reference-calibrated forecast')
    close(trial['greatest_possible_forecast_MeV'], 2*anchor, 'composition maximum')
    return {'initial_herald': '1/384', 'gap': gap, 'pulse_coefficient': beta,
            'four_mark_herald_observed': zero_four, 'four_mark_theoretical_herald': '8281/68719476736',
            'six_signed_pulse_tables': 6*4*81, 'one_anchor_upper_bound_MeV': 2*anchor,
            'within_calorimeter_binding_excess': 0}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipt', type=Path, default=Path(__file__).resolve().parents[1]/'results.json')
    parser.add_argument('--weaken-sharp', action='store_true', help='test the contrary weak-aperture hypothesis')
    args = parser.parse_args()
    try:
        data = args.receipt.read_bytes()
        threshold = Path(__file__).resolve().parents[1]/'THRESHOLDS.json'
        report = audit(json.loads(data), json.loads(threshold.read_bytes()), args.weaken_sharp)
    except ValueError as exc:
        raise SystemExit(f'FAIL: {exc}')
    print(json.dumps({'receipt_sha256': hashlib.sha256(data).hexdigest(), **report}, sort_keys=True))
