"""Test a calibrated meeting order on a separate panel of full settlements."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from .. import trial_booking as booking
from ..paired_signals.standalone import KERNEL
from ..registration import fresh, split
from ..surface_recovery import common
from . import check, later, meetings, paths, placement

KEYS = [f'L2-{j}' for j in range(5010093, 5106093, 1000)]


def measure(entry):
    key, info, tape, spindle, loom = entry
    peers = np.asarray(info['partners'])
    ticks, _ = meetings.solve(peers)
    chart = ticks/ticks.max()
    first, n = paths.extract(info, tape, spindle, loom)
    later_reports = list(later.trace(info, tape, spindle, loom, charge_error=True))
    reports = [(0, first, n, 0.)]+later_reports
    difference, direct = check.compare(info, tape, chart, reports)
    scores, fixed = placement.score(first, chart)
    if later_reports:
        grouped = {tag: np.concatenate([r[tag] for _, r, _, _ in later_reports])
                   for tag in paths.ROUTES}
        other, high = placement.score(grouped, chart)
        scores += other
        fixed += high
    counts = Counter({tag: sum(len(data[tag]) for _, data, _, _ in reports)
                      for tag in paths.ROUTES})
    counts.update(reports=len(reports), answers=sum(r[2] for r in reports))
    counts['skipped'] = counts['answers']-sum(counts[tag] for tag in paths.ROUTES)
    drift = [error for _, _, _, error in reports]
    return key, peers, counts, scores, fixed, difference, drift, direct


def evaluate(root, workers):
    pins = {arm: booking.digest(root/arm/'manifest.json') for arm in fresh.ARMS}
    if pins != json.loads(Path(__file__).with_suffix('.json').read_bytes())['manifests']:
        raise ValueError('different shared clock panel')
    stream = split.deliveries(root, keys=KEYS, manifests=pins)
    agendas, counts, exceptions = {}, Counter(), []
    nodes = np.zeros((placement.ORDER, placement.ORDER))
    control = np.zeros(4)
    loom = direct = links = 0.
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for key, peers, group, scores, fixed, error, drift, losses in pool.map(measure, stream):
            agendas[key] = peers
            counts.update(group)
            nodes += scores
            control += losses
            loom += fixed
            direct = max(direct, error)
            links = max(links, max(drift))
            exceptions.extend(dict(key=key, report=t+1, error=e)
                              for t, e in enumerate(drift) if e > 1.e-8)
    if list(agendas) != KEYS:
        raise ValueError('incomplete paired test')
    n = counts['answers']-counts['skipped']
    spindle = placement.bounds(nodes, n, link_error=links)
    # Independently check the positive placement chosen in the first analysis.
    example = np.polynomial.chebyshev.chebval2d(2*53/64-1, 2*11/64-1, placement.polynomial(nodes))
    controls = np.array([control[0], control[1]-control[0], control[-1]-control[0]])
    primary = np.array([spindle['reference'], spindle['widest'], example-spindle['reference']])
    if not np.all(abs(controls-primary) <= spindle['slack']):
        raise ValueError('the direct losses exceed the numerical allowance')
    return dict(kernel=KERNEL, receivers=[0, 319], manifests=pins, counts=counts, selected=n,
                largest_link_difference=links, largest_probability_difference=direct,
                over_initial_tolerance=exceptions,
                spindle=spindle, direct_check=dict(reference=float(controls[0]),
                                                   widest=float(controls[1]),
                                                   witness=float(controls[2])),
                loom=dict(reference=loom, excess=0.),
                agendas=meetings.survey(agendas))


def run(root, previous, cases, workers):
    result = evaluate(root, workers)
    for name, keys in [('common', common.KEYS), ('relay', cases)]:
        with_agenda = {}
        for key in keys:
            with np.load(previous/f'{key}.npz') as raw:
                with_agenda[key] = raw['peer']
        result[name] = meetings.survey(with_agenda, cases if name == 'relay' else None)
    factor = max(v['sum']/v['span'] for v in result['relay']['events'])
    result['max_return_fraction'] = factor*result['spindle']['outer']['span_max']
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fresh', type=Path)
    parser.add_argument('previous', type=Path)
    parser.add_argument('cases', type=Path)
    parser.add_argument('--generate', type=Path, help='standalone Collider path')
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if args.generate:
        fresh.generate(args.fresh, args.generate, KEYS)
    result = run(args.fresh, args.previous, later.cases(args.cases), args.workers)
    body = json.dumps(result, indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
