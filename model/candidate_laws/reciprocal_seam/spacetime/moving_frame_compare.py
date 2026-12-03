"""Test which frame changes are distinguishable on a Level 202 shared event interval."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..openwave.row_30.cross_level import RUNS, level202_rows, require
from ..observer_tests.causality.observer_past import measure as replay_order
from ..observer_tests.causality.order_geometry import analyze as place_order


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / 'moving-frame-compare.json'
APPROACH, HELD = 1597151118, ((1597151113, 3), (1597151106, 3))


def relations(display):
    """Compute all strict ancestry with integer reachability masks."""
    ids = [node['index'] for node in display['nodes']]
    require(ids == list(range(len(ids))), 'Display events are not an indexed topological order')
    pred = [0] * len(ids)
    for a, b in sorted(display['covers'], key=lambda e: e[1]):
        require(a < b, 'Out-of-order dependency')
        pred[b] |= (1 << a) | pred[a]
    return tuple(1 if pred[b] & (1 << a) else 0 for a, b in combinations(ids, 2))


def intervals(chart):
    out = []
    for a, b in combinations(chart, 2):
        d = [q - p for p, q in zip(a, b, strict=True)]
        proper = d[0]**2 - sum(x**2 for x in d[1:])
        if proper == 0:
            out.append(2)
        elif proper > 0:
            out.append(1 if d[0] > 0 else -1)
        else:
            out.append(0)
    return tuple(out)


def countermodels(points, events, native):
    # Translation and common velocity are fixed within each comparison. A
    # common-slicing rival shares the moving origin's entire local clock and
    # the Lorentz map's spatial readings; it differs only off that origin.
    b_rows = [i for i, (owner, _) in enumerate(events) if owner == APPROACH]
    crossing = points[events.index((APPROACH, 2))][0]
    held = [events.index(key) for key in HELD]
    dx = points[held[1]][1] - points[held[0]][1]
    require(points[held[0]][0] == points[held[1]][0] and dx > 0, 'Discriminator needs a separated same-A-time pair')
    considered = []
    for n in range(3, 65):
        q = Q(1, n)
        v = 2*q/(1+q*q)
        gamma = (1+q*q)/(1-q*q)
        panels = []
        for u in (v, -v):
            fixed = [(Q(t-crossing), u*(t-crossing) if i in b_rows else Q(x), Q(y))
                     for i, (t, x, y) in enumerate(points)]
            lorentz = [(gamma*(t-u*x), gamma*(x-u*t), y) for t, x, y in fixed]
            common = [(t/gamma, gamma*(x-u*t), y) for t, x, y in fixed]
            fail = [sum(x != y for x, y in zip(intervals(chart), native, strict=True))
                    for chart in (fixed, lorentz, common)]
            panels.append((u, fixed, lorentz, common, fail))
        considered.append([n, *[p[-1] for p in panels]])
        if all(not any(p[-1]) for p in panels):
            break
    else:
        raise ValueError('No all-pair witness in the prespecified rational grid')

    reports, holdout = [], []
    for u, fixed, lorentz, common, fail in panels:
        require(all(lorentz[i] == common[i] == (fixed[i][0]/gamma, 0, 0) for i in b_rows),
                'Local calibration at the frame origin differed')
        require(all(l[1:] == c[1:] for l, c in zip(lorentz, common, strict=True)), 'Unequal spatial readings')
        dl = lorentz[held[1]][0] - lorentz[held[0]][0]
        dc = common[held[1]][0] - common[held[0]][0]
        require(dl == -gamma*u*dx and dc == 0, 'Time shear prediction differs')
        holdout.append([[lorentz[i][0] for i in held], [common[i][0] for i in held]])
        reports.append({
            'assigned_frame_origin_velocity_over_chart_cone_unit': str(u),
            'causal_mismatches_fixed_chart_lorentz_common_slice': fail,
            'same_time_values_on_all_local_origin_events_in_both_models': [str(lorentz[i][0]) for i in b_rows],
            'held_remote_time_differences_lorentz_and_common_slice': [str(dl), str(dc)],
        })
    require(holdout[0][0][1]-holdout[0][0][0] == -(holdout[1][0][1]-holdout[1][0][0]),
            'Reversing the motion must reverse the proposed simultaneity signal')
    return v, gamma, holdout, {
        'scope': 'Exact chart countermodels on the same authenticated events. Coordinates, the moving origin, '
                 'and the local clock readings used for calibration are grants, not observations.',
        'speed_grid_parameter_and_mismatches_each_sign': considered,
        'gamma': str(gamma),
        'origin_events_with_same_readings_in_both_models': [list(events[i]) for i in b_rows],
        'same_spatial_coordinates_in_both_models_at_all_event_keys': len(events),
        'held_same_a_time_event_keys': [list(e) for e in HELD],
        'held_a_chart_separation_along_motion': str(dx),
        'branches': reports,
    }


def clock_control(holdout, gamma):
    """Sensitivity only, with declared timing inputs and registered two-mode hand."""
    gap = (5 - sqrt(5)) / 2
    rng = np.random.default_rng(20261203301)
    shots = 1 << 20
    # 2 motion signs * 2 timing models * 2 remote events * 2 quadratures,
    # then 2 models * 2 clocks * 2 quadratures for the reunion control.
    radius = sqrt(log(2 * 24 / .01) / (2 * shots))

    def acquire(times):
        # The declared phase instrument scale is one pi/6 exposure per ten
        # chart units. Keep a common positive origin without using the held tag.
        exposure = 4 + np.asarray([float(t) for t in times])/10
        arg = pi/6*gap*exposure
        p = 1/6 + np.stack([np.cos(arg), np.sin(arg)], axis=-1)/(4*sqrt(3))
        counts = rng.binomial(shots, p)
        require(np.max(abs(counts/shots - p)) <= radius, 'Clock draw outside joint band')
        return counts

    signed = []
    for l, g in holdout:
        lc, gc = acquire(l), acquire(g)
        require(np.max(abs(np.diff(lc/shots, axis=0))) > 4*radius and
                np.max(abs(np.diff(gc/shots, axis=0))) <= 2*radius,
                'Commissioned clocks do not discriminate the time shear')
        signed.append({'lorentz_counts': lc.tolist(), 'common_slice_counts': gc.tolist()})

    # Countercheck for a resolver independent of distant synchronization.
    # Clocks start and finish together; the traveller reverses at halfway.
    # This universal-tick rival is a different physical clock law, not the
    # synchronized-coordinate rival that fit the moving observer's hand.
    elapsed = Q(400)
    proper = elapsed/gamma
    lc, gc = acquire([elapsed, proper]), acquire([elapsed, elapsed])
    require(np.max(abs(np.diff(lc/shots, axis=0))) > 4*radius and
            np.max(abs(np.diff(gc/shots, axis=0))) <= 2*radius,
            'Commissioned reunion control fails to resolve the differential')
    return {
        'scope': 'Supplied timing laws drive calibrated two-mode phase probabilities. '
                 'These are sensitivity checks, not physical clock readings or independent boost evidence.',
        'copies_per_quadrature_and_head': shots, 'joint_99_counting_halfwidth': round(radius, 9),
        'held_remote_event_counts_for_both_motion_signs': signed,
        'reunion': {'lorentz_elapsed_chart_units_stay_and_travel': [str(elapsed), str(proper)],
                    'universal_tick_elapsed_chart_units_stay_and_travel': [str(elapsed)]*2,
                    'lorentz_counts': lc.tolist(), 'universal_tick_counts': gc.tolist()},
    }


def run(material):
    audit, _ = replay_order(material)
    trusted = json.loads((HERE.parent/'observer_tests/causality/observer-past.json').read_text())
    require(audit == trusted, 'The two native pasts differ from the archived receipt')
    witness = place_order(audit)
    events = [tuple(key) for key in witness['events_in_coordinate_order']]
    points = witness['flat_two_space_one_time_coordinates_t_x_y']
    order = relations(audit['display'])
    require(intervals(points) == order and tuple(sorted(set(order))) == (0, 1), 'Base chart does not fit')

    release = json.loads((RUNS/'level202-r3000/level202-central.json').read_text())
    fetch = level202_rows(material, release)
    native_appointment_hands = []
    for owner in sorted(set(k for k, _ in events)):
        _, row = fetch(np.uint64(owner))
        if row[22] == 1:
            native_appointment_hands.append({'owner': owner, 'clock_bits': int(row[33]),
                'exposures': [int(row[i])+256*int(row[i+1]) for i in (40,42)]})
    require(APPROACH not in {row['owner'] for row in native_appointment_hands}, 'Moving-origin candidate has a novel hand')
    # Productive event and source terminal event have different record schemas.
    # A nonempty terminal hand is not a timestamp at any of the causal keys.
    counts = Counter(order)
    v, gamma, holdout, report = countermodels(points, events, order)
    return {
        'schema': 'reciprocal-seam-v3.moving-frame-compare.v1',
        'native': {'observers': [audit['center_offset'], audit['neighbor_view']['second_receiver_offset']],
                   'shared_events_through_version_16': audit['neighbor_view']['shared_events'],
                   'shared_immediate_dependencies': audit['neighbor_view']['shared_covers_verified_on_both'],
                   'selected_event_count': len(events), 'ordered_pairs': counts[1], 'incomparable_pairs': counts[0],
                   'terminal_appointment_hands_on_selected_owners': native_appointment_hands,
                   'proper_clock_samples_at_selected_production_event_keys': 0,
                   'independently_surveyed_physical_motion_of_frame_origin': None,
                   'input_archive_sha256': audit['archive_sha256'],
                   'causal_order_sha256': audit['order_uncompressed_json_sha256']},
        'conditional_chart_test': report,
        'motion_scale_as_fraction_of_granted_chart_cone_speed': str(v),
        'supplied_clock_controls': clock_control(holdout, gamma),
        'native_frame_transform_selected': None,
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('material', type=Path)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    result = run(args.material)
    if args.verify:
        require(result == json.loads(RECEIPT.read_text()), 'Moving-frame receipt differs')
    else:
        print(json.dumps(result, indent=2))
