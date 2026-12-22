"""Summarize the AWS checkpoints and the four separately replayed records."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations
import json
from math import sin
from pathlib import Path


def read(directory, filename):
    return json.loads((directory / filename).read_text())


def disjoint(intervals):
    return max(lo for lo, _ in intervals) > min(hi for _, hi in intervals)


def shell_interval(moving, rest, reference, momentum):
    """Reconstruct the squared-energy difference at the monotone corners."""
    if reference + min(moving[0], rest[0]) <= 0:
        raise ValueError('the shell interval assumes positive formation energies')
    denominator = 4 * sin(momentum / 2)**2
    return [(a - b) * (2 * reference + a + b) / denominator
            for a, b in ((moving[0], rest[1]), (moving[1], rest[0]))]


def review(cloud, recovery):
    plan = read(cloud, 'manifest.json')
    progress = read(cloud, 'progress.json')
    repaired = set(progress['failures'])
    if repaired and read(recovery, 'manifest.json')['tasks'] != plan['tasks']:
        raise ValueError('the recovery plan must match the cloud plan')
    overall = Counter()
    by_dressing = defaultdict(Counter)
    shells = defaultdict(lambda: defaultdict(dict))
    strongest = None
    largest_basis = None
    for task in plan['tasks']:
        length, defects, strength = task
        case = f'L{length:02}-d{defects:02}-k{strength:02}'
        filename = f'{case}.json'
        folder = recovery if case in repaired else cloud
        row = read(folder, filename)
        if not row['done'] or task != [row['length'], row['defects'], row['strength']]:
            raise ValueError(f'missing finished comparison for {case}')
        group = by_dressing[f'k{strength:02}-d{defects:02}']
        group['cases'] += 1
        group['complete_basis'] += row['complete_basis']
        group['tight_operator'] += row['operator_enclosures_tight']
        if largest_basis is None or row['solved_orbits'] > largest_basis['solved_orbits']:
            largest_basis = {'case': case, **{key: row[key] for key in (
                'solved_orbits', 'checked_orbits', 'all_orbits', 'depth')}}
        for held in row['momenta'][1:]:
            group['held_momenta'] += 1
            low, high = held['recoil']
            group['operator_positive'] += low > 0
            group['operator_negative'] += high < 0
            group['operator_crosses_zero'] += low <= 0 <= high
            group['both_clocks_unwrapped'] += held['both_clocks_resolved']
            group['cosine_excluded'] += not held['one_cosine_compatible']
            for label, detector in held['detectors'].items():
                clock = detector.get('clock_recoil_interval')
                group[f'{label}_clock_positive'] += bool(clock and clock[0] > 0)
                group[f'{label}_clock_negative'] += bool(clock and clock[1] < 0)
            interval = shell_interval(held['line']['offset_interval'],
                                      row['rest']['offset_interval'],
                                      row['sharp_reference'], held['momentum'])
            shells[length, strength][held['mode']][defects] = (interval, low > 0)
            ramp = held['detectors']['phase_ramp']['ideal_rate_interval']
            flag = held['detectors']['vacancy_flag']['ideal_rate_interval']
            if low > 0 and flag[1] > 0:
                ratio = ramp[0] / flag[1]
                if strongest is None or ratio > strongest['ratio_lower_bound']:
                    strongest = dict(case=case, mode=held['mode'], recoil=[low, high],
                                     phase_ramp=ramp, vacancy_flag=flag, ratio_lower_bound=ratio)
    for group in by_dressing.values():
        overall.update(group)

    shell_checks = Counter()
    for modes in shells.values():
        for records in modes.values():
            shell_checks['width_contrast_momentum_groups'] += 1
            shell_checks['common_shell_excluded_groups'] += disjoint([r[0] for r in records.values()])
            for triple in combinations([r[0] for r in records.values() if r[1]], 3):
                shell_checks['positive_recoil_triple_momentum_comparisons'] += 1
                shell_checks['positive_recoil_triple_shell_excluded'] += disjoint(triple)
        for triple in combinations(next(iter(modes.values())), 3):
            comparisons = [records[d] for records in modes.values() for d in triple]
            if all(positive for _, positive in comparisons):
                shell_checks['triples_positive_at_every_held_momentum'] += 1
                shell_checks['such_triples_excluding_common_shell'] += disjoint(
                    [interval for interval, _ in comparisons])
    return dict(cloud_cases=progress['completed'], recovered_cases=sorted(repaired),
                cloud_elapsed_seconds=progress['elapsed_seconds'], overall=dict(overall),
                by_dressing={key: dict(value) for key, value in sorted(by_dressing.items())},
                shell_checks=dict(shell_checks), largest_solved_basis=largest_basis,
                largest_aperture_contrast_with_positive_recoil=strongest)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('cloud', type=Path)
    parser.add_argument('recovery', type=Path)
    args = parser.parse_args()
    print(json.dumps(review(args.cloud, args.recovery), indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
