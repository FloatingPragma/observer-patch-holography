"""Grade one forecast per mode and horizon, retaining missed endpoints."""

import argparse
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np

from .. import trial_booking as booking
from ..paired_signals.standalone import KERNEL
from ..registration import fresh, split
from .forecast import predict, trajectory
from .reports import ALPHA, CUT, H, S, loops, prefix, transfers

KEYS = [f'L2-{seed}' for seed in range(1378093, 1442093, 1000)]
CONTROLS = ('zero', 'constant', 'reverse', 'transfers')
LIMIT = NormalDist().inv_cdf(1-.01/(2*16))
RECEIPT = Path(__file__).with_name('results.json')


def contrast(basis, answer, proposed, control, rows, columns):
    """Push the whole forecast difference through the detector at each common report."""
    delta = proposed-control
    advantage = delta@(2*answer-proposed-control)
    squared = 0.
    for t in np.unique(rows):
        take = rows == t
        weights = basis.corners[:, columns[take]]@delta[take]
        squared += weights@weights
    return float(advantage), float(4*ALPHA/S*squared)


def compare(basis, forecast, lag, loop, electric, forced):
    columns = np.flatnonzero((lag > 0) & (lag <= len(loop)))
    rows = lag[columns]-1
    answer = loop[rows, columns]
    direct = forecast.direct[rows, columns]
    response = forced[rows, columns]
    alternatives = [(direct, np.zeros_like(direct)),
                    (direct, forecast.held[columns]),
                    (direct, forecast.reversed_p[rows, columns]),
                    (direct+response, response)]
    tests = [contrast(basis, answer, a, b, rows, columns) for a, b in alternatives]
    y = electric[rows, columns]
    scale = H*basis.k[columns]
    second = []
    for a, b in alternatives:
        gain = np.sum((y-b)**2-(y-a)**2)
        variance = (8/S)*np.sum(((a-b)/scale)**2)
        second.append((float(gain), float(variance)))
    return dict(scheduled=int(np.count_nonzero(lag)), observed=len(columns),
                loop=tests, electric=second)


def evaluate(info, tape):
    n = len(tape['rate'])
    if n < CUT:
        return dict(writes=n, status='short')
    data = prefix(info, tape)
    forecast = predict(data)
    if forecast is None:
        return dict(writes=n, status='calibration')
    # Only the grader can see the suffix. The conditional control gets transfers alone.
    basis = data.basis
    stop = min(n, 2*CUT)
    loop = loops(tape['rate'][CUT:stop], basis)
    span = slice(CUT, stop)
    drive = transfers(info, span, basis)
    k = basis.k
    opening = (tape['lo'][span]+tape['hi'][span])/2
    electric = ((opening-tape['close'][span])@basis.seams+drive)/(H*k)
    forced = trajectory(k, forecast.coefficient*k, forecast.r, 0*k, 0*k, drive[:-1])
    panels = {}
    for name, mask in [('all', True), ('long', forecast.long)]:
        for label, horizon in zip(('half', 'full'), forecast.lag, strict=True):
            panels[name+'_'+label] = compare(basis, forecast, horizon*mask, loop, electric, forced)
    return dict(writes=n, status='frozen', gain=forecast.gain,
                coefficient=float(forecast.coefficient), panels=panels)


def bounds(values):
    a, v = np.array(values).reshape(-1, 2).T
    radius = LIMIT*np.sqrt(v.sum())
    drop = a.sum()-a
    return dict(improved=int(np.sum(a > 0)), advantage=float(a.sum()), radius=float(radius),
                omit_one=[float(min(drop)), float(max(drop))] if len(a) else None)


def summarize(records):
    """The detector bound has no sampling or extrapolation interpretation."""
    fixed = [entry for entry in records.values() if entry['status'] == 'frozen']
    result = {}
    for name in ('all_half', 'all_full', 'long_half', 'long_full'):
        panel = [entry['panels'][name] for entry in fixed]
        hits = [row for row in panel if row['observed']]
        tests = {}
        for j, control in enumerate(CONTROLS):
            first = [row['loop'][j] for row in hits]
            second = [row['electric'][j] for row in hits]
            diff = [(a-b, u+v) for (a, u), (b, v) in zip(first, second, strict=True)]
            tests[control] = dict(loop=bounds(first), electric=bounds(second), difference=bounds(diff))
        result[name] = dict(starts=len(hits), scheduled=sum(r['scheduled'] for r in panel),
                            observed=sum(r['observed'] for r in panel), tests=tests)
    return result


def read(root, pins):
    records = {key:evaluate(info, tape) for key, info, tape, _, _ in
               split.deliveries(root, keys=KEYS, manifests=pins)}
    return dict(kernel=KERNEL, manifests=pins, starts=len(KEYS),
                short=sum(r['status'] == 'short' for r in records.values()),
                failed=sum(r['status'] == 'calibration' for r in records.values()),
                panels=summarize(records), records=records)


def save(results):
    """Keep the per-start contributions available for independent aggregation."""
    header = {k:v for k, v in results.items() if k != 'records'}
    lines = [json.dumps(header, allow_nan=False, indent=2).rstrip()[:-1].rstrip()+',',
             '  "records": {']
    for key, row in results['records'].items():
        lines.append(f'    "{key}": '+json.dumps(row, allow_nan=False)+',')
    lines[-1] = lines[-1].removesuffix(',')
    with RECEIPT.open('x', encoding='utf8', newline='\n') as out:
        out.write('\n'.join(lines+['  }', '}', '']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    parser.add_argument('--register', action='store_true')
    args = parser.parse_args()
    if args.generate:
        fresh.generate(args.root, args.generate, KEYS)
    if args.register:
        pins = {a:booking.digest(args.root/a/'manifest.json') for a in fresh.ARMS}
    else:
        pins = json.loads(RECEIPT.read_bytes())['manifests']
    results = read(args.root, pins)
    if args.register:
        save(results)
    print(json.dumps({k:v for k, v in results.items() if k != 'records'},
                     indent=2, allow_nan=False))
