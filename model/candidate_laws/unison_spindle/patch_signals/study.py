"""Replay both Level 2 comparisons, including the independent checks."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path

from ..local_exposure import panel
from ..paired_signals import standalone
from . import audit, clock, records, score, signal
from .apparatus import apparatus

PLAN = '03d4745887ba384b5d829ff50089753d8533827bff69ea7f5d64face2a9669ac'


def measure(job):
    sample, folder, key, books = job
    info, tape, receipts = records.delivered(folder, key, books)
    if sample in ('initial', 'repeat'):
        patches = apparatus()[1]
        meters = [clock.predict(p, *clock.disclose(info, tape, p)) for p in patches]
        decisions = [[m.read(tape['rate'][t, p.corners]) for t in (2, 3)]
                     for p, m in zip(patches, meters, strict=True)]
        audit.clocks(info, tape, meters)
        data = decisions, [m.risk() for m in meters]
    elif info['passes'] < signal.LAST:
        data = None
    else:
        data = tuple(signal.trials(info, tape))
        audit.signals(info, tape, data)
    return sample, key, receipts, data


def summarize(sample, rows):
    result = dict(starts=len(rows), home160_sha256=panel.digest({k: r for k, r, _ in rows}))
    if sample in ('initial', 'repeat'):
        result.update(clock.summarize([data for _, _, data in rows]))
        return result

    result['short'] = [k for k, _, data in rows if data is None]
    live = [(k, data) for k, _, data in rows if data is not None]
    for i, label in enumerate(('to160', 'to0')):
        selected = [data[i] for _, data in live if data[i] is not None]
        result[label] = dict(missing=[k for k, data in live if data[i] is None],
                             matched=score.score(selected),
                             crossed=score.score(selected, crossed=True))
    return result


def study(returns, initial, repeat, workers):
    plan = Path(__file__).with_name('PLAN.md').read_text(encoding='utf-8')
    if sha256(plan.encode()).hexdigest() != PLAN:
        raise ValueError('changed replication plan')
    jobs = [*records.exposures(initial, repeat), *records.returns(returns)]
    if len(jobs) != 992 or len({job[2] for job in jobs}) != len(jobs):
        raise ValueError('missing or duplicated booking')
    groups = defaultdict(list)
    with ProcessPoolExecutor(workers) as pool:
        for i, (sample, key, receipts, data) in enumerate(pool.map(measure, jobs), 1):
            groups[sample].append((key, receipts, data))
            if i % 32 == 0:
                print(f'{i}/{len(jobs)} settled pairs checked', flush=True)
    return dict(kernel=standalone.KERNEL, plan=PLAN, receivers=[0, 160, 319],
                **{name: summarize(name, rows) for name, rows in groups.items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('returns', 'initial', 'repeat'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    results = study(args.returns, args.initial, args.repeat, args.workers)
    args.out.write_text(panel.dump(results)+'\n', encoding='utf-8', newline='\n')
