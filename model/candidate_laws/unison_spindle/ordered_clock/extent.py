"""Follow-up on the fresh readings. How large could the greatest chain be?"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.special import betaincinv

from ...unison_loom import reader
from .. import trial_booking as booking
from . import order, panel, study

EXTRA = (('B37', 'B38'), ('B38', 'A41'), ('A22', 'A41'), ('A27', 'A38'))
RISK = .01


def split(info, model):
    """Use the next meeting of 66 and 78 inside the weakest return."""
    grid = reader.layout(info)
    e, = np.flatnonzero((grid.pair == [66, 78]).all(axis=1))
    pivot = 38*(len(grid.pair)+grid.n)+int(e)
    model.markers['B38'] = pivot
    j, = model.eligible('B37', 'A41')
    if not (order.reachable(model.graph, model.begin[j])[pivot]
            and order.reachable(model.graph, pivot)[model.finish[j]]):
        raise ValueError('pivot outside the sole clock interval')
    if any(len(model.eligible(*pair)) for pair in EXTRA[:2]):
        raise ValueError('another clock inside a subdivision')
    return int(j)


def limits(k, n, risk):
    """Two-sided exact binomial limits padded for numerical error."""
    k = np.asarray(k)
    lower = betaincinv(np.maximum(k, 1), n-k+1, risk/2)
    upper = 1-betaincinv(np.maximum(n-k, 1), k+1, risk/2)
    return (np.maximum(np.where(k > 0, lower, 0.)-order.TOL, 0.),
            np.minimum(np.where(k < n, upper, 1.)+order.TOL, 1.))


def extent(model, ids, counts, risk, j):
    lo, hi = limits(counts[ids], len(panel.FRESH), risk)
    nominal = model.probability[ids, j]
    stopped = model.probability[ids, 0]
    upper = np.zeros(len(counts))
    upper[ids] = np.maximum(order.angle(hi)-order.angle(stopped-order.TOL),
                            order.angle(stopped+order.TOL)-order.angle(lo))
    result = {}
    for pair in order.PAIRS+EXTRA:
        subset = model.eligible(*pair)
        if not np.isin(subset, ids).all():
            raise ValueError('uncovered clock')
        result['-'.join(pair)] = model.chain(subset, upper)[0]
    missed = ids[(nominal < lo) | (nominal > hi)]
    return dict(upper=result, outside=missed.tolist())


def measure(base, fresh, workers, table):
    info, tape = study.match(base)
    model = order.prepare(info, tape)
    single = split(info, model)
    ids = model.eligible('A22', 'A41')
    rows, digest = study.collect(fresh, panel.FRESH, order.ARMS, workers, model)
    comparison = panel.HERE/'results.json'
    if digest != json.loads(comparison.read_bytes())['manifests']['fresh']:
        raise ValueError('unmatched repeats')
    risk = RISK/(len(ids)*len(order.ARMS))
    counts = [np.sum([rows[i, arm] for i in panel.FRESH], axis=0) for arm in order.ARMS]
    arms = {arm: extent(model, ids, count, risk, j)
            for j, (arm, count) in enumerate(zip(order.ARMS, counts, strict=True), 1)}
    with table.open('w', encoding='utf8', newline='') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow(['id', 'home', 'reset', 'destination', 'read', 'stopped',
                      'spindle_mean', 'loom_mean', 'spindle_positive', 'loom_positive'])
        for i in ids:
            out.writerow([i, *model.labels(i), *model.probability[i], *[k[i] for k in counts]])
    return dict(results_sha256=booking.digest(comparison), hands=len(ids),
                single=single, per_sign=risk, **arms)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('base', type=Path)
    parser.add_argument('fresh', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--table', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = measure(args.base, args.fresh, args.workers, args.table)
    args.out.write_bytes((json.dumps(result, indent=2, allow_nan=False)+'\n').encode())
