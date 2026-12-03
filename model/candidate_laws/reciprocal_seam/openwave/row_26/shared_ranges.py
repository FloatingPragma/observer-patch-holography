"""Predict two observers' echo durations from a third observer's shared itineraries."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from .regional_ranging import CENTER, tag_instrument

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "exterior-source-observations.npz"
RESULT = HERE / "shared-ranges.json"


def survey(graph, words):
    closed, _ = tag_instrument(graph, words)
    delays = {}
    launches = [sorted(set(map(int, row[row != 65535] >> 4)) - {0}) for row in words]
    for peer in range(len(graph)):
        if peer != CENTER:
            delay = closed((peer,))
            if delay is not None:
                delays[peer] = delay
    panel = []
    later = Counter()
    second_differences = Counter()
    change_from_first = Counter()
    triple_witnesses = {}
    for a, b in combinations(sorted(delays), 2):
        tours = [closed((a, b)), closed((b, a))]
        if tours[0] is None or tours[0] != tours[1]:
            continue
        # The predicted A–B return uses twice the middle leg under the static
        # reciprocal interpretation. All its inputs are local durations at 13.
        prediction = 2 * tours[0] - delays[a] - delays[b]
        if prediction <= 0:
            continue
        early = [closed((b,), center=a), closed((a,), center=b)]
        late_counts = Counter()
        first_shift = None
        for owner, peer in [(a, b), (b, a)]:
            consecutive = {}
            first_duration = early[0 if owner == a else 1]
            if first_duration is not None:
                consecutive[0] = first_duration
            for launch in launches[owner]:
                measured = closed((peer,), center=owner, launch=launch)
                if measured is None:
                    late_counts['censored'] += 1
                else:
                    late_counts['returned'] += 1
                    late_counts['matched'] += int(measured == prediction)
                    consecutive[launch] = measured
                    if first_duration is not None:
                        change_from_first[measured - first_duration] += 1
                    if first_shift is None and first_duration is not None and measured != first_duration:
                        first_shift = {'launching_owner': owner, 'reflector': peer,
                                       'launch_version': launch, 'return_duration': measured,
                                       'first_duration': first_duration}
            for start in sorted(consecutive):
                if start + 1 not in consecutive or start + 2 not in consecutive:
                    continue
                readings = [consecutive[start + j] for j in range(3)]
                curvature_in_versions = readings[0] - 2 * readings[1] + readings[2]
                second_differences[curvature_in_versions] += 1
                triple_witnesses.setdefault(str(curvature_in_versions), {
                    'launching_owner': owner, 'reflector': peer, 'first_launch': start,
                    'return_durations': readings,
                })
        later.update(late_counts)
        panel.append({
            'reflectors': [a, b], 'central_echoes': [delays[a], delays[b]],
            'reciprocal_central_tour': tours[0], 'predicted_endpoint_return': prediction,
            'endpoint_returns_at_launch_zero': early, 'later_endpoint_checks': dict(late_counts),
            'first_observed_duration_shift': first_shift,
        })
    time_series = {
        'later_minus_first_duration_counts': {str(k): v for k, v in sorted(change_from_first.items())},
        'second_difference_on_three_successive_launch_versions': {str(k): v for k, v in sorted(second_differences.items())},
        'triple_witnesses': triple_witnesses,
    }
    return panel, dict(later), time_series


def measure():
    with np.load(SOURCE, allow_pickle=False) as data:
        graph = data['neighbors']
        words = data['first_receipts']
        alternate = data['alternate_enrollment_history']
        reachable = words != 65535
        comparisons = 0
        for design in data['histories']:
            for pair in design:
                for arm in pair:
                    # The relay uses versions and named suppliers. Validate the
                    # sharp values transported on those dependencies in every arm.
                    if not np.array_equal(arm != 65535, reachable):
                        raise ValueError('Reachability differs')
                    if not np.array_equal(arm[reachable] & 0xfff3, words[reachable] & 0xfff3):
                        raise ValueError('Different measured event or ingress slot')
                    present = np.broadcast_to(np.diag(arm) & 12, arm.shape)
                    if not np.array_equal(arm[reachable] & 12, present[reachable]):
                        raise ValueError('Named source values were not preserved')
                    comparisons += 1
    panel, later, time_series = survey(graph, words)
    control, _, _ = survey(graph, alternate)
    other = {tuple(p['reflectors']): p for p in control}
    held = [(r, p['predicted_endpoint_return']) for p in panel for r in p['endpoint_returns_at_launch_zero'] if r is not None]
    compared = [p for p in panel if tuple(p['reflectors']) in other]
    scales = {}
    for trial in panel:
        for (owner, peer), received in zip((trial['reflectors'], trial['reflectors'][::-1]),
                                            trial['endpoint_returns_at_launch_zero'], strict=True):
            if received is None:
                continue
            predicted = trial['predicted_endpoint_return']
            scales.setdefault(owner, {}).setdefault(str(Fraction(received, predicted)), {
                'peer': peer, 'observed_duration': received, 'predicted_duration': predicted,
            })
    conflicts = [{'owner': owner, 'ratios_and_witnesses': witness}
                 for owner, witness in sorted(scales.items()) if len(witness) > 1]
    return {
        'law': 'Reciprocal Seam v3, complete 80-observer sphere, seed 2026120113',
        'instrument': 'Added named challenge and immediate acknowledgement relayed only along supplier-certified journal reads. One unit per productive version at the measuring observer. Each endpoint launches its own challenge. Absolute proper time and the bulk metric have no assigned value.',
        'center': CENTER, 'tested_native_arms_with_identical_relay_dependencies': comparisons,
        'center_selected_pairs': len(panel), 'possible_first_endpoint_returns': 2 * len(panel),
        'first_returns_recorded': len(held),
        'first_returns_matching_prediction': sum(r == expected for r, expected in held),
        'both_endpoints_recorded': sum(all(t is not None for t in p['endpoint_returns_at_launch_zero']) for p in panel),
        'later_launches': later, 'repeated_reciprocal_range_measurements': time_series,
        'control_enrollment_shared_pairs': len(compared),
        'control_shared_pairs_with_changed_prediction': sum(p['predicted_endpoint_return'] != other[tuple(p['reflectors'])]['predicted_endpoint_return'] for p in compared),
        'owners_with_first_endpoint_return': len(scales),
        'owners_inconsistent_with_a_single_clock_rescaling': conflicts,
        'pairs_with_a_measured_later_change_relative_to_own_first_return': sum(p['first_observed_duration_shift'] is not None for p in panel),
        'panel': panel}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    result = measure()
    if args.verify:
        if result != json.loads(RESULT.read_text()):
            raise SystemExit('Shared range readings differ from the deposit')
        print('Verified observer 13 predictions, independently centred returns and enrollment control.')
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
