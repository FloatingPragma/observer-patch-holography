"""Read the quiet records individually and challenge them with the paired pulses."""
import argparse
from dataclasses import asdict
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import betaln, ndtr, ndtri
from scipy.stats import binomtest

from .. import clock_trial, trial_booking as booking
from . import records, run

THRESHOLD = log(1000)
S = 1/3


def interval(n, k):
    """Time-uniform Bernoulli confidence set mapped to units of half-contrast."""
    if not 0 < k < n:
        raise ValueError('no finite two-sided estimate')
    def gap(p):
        return betaln(k+1, n-k+1)-k*log(p)-(n-k)*log(1-p)-THRESHOLD
    p = k/n
    ends = [brentq(gap, 1.e-14, p), brentq(gap, p, 1-1.e-14)]
    return ndtri(np.array([ends[0]-1.e-10, p, ends[1]+1.e-10]))/sqrt(S)


def summarize(row):
    n, hits, witness, agreement, n1, k1, n2, k2 = map(int, row)
    a, b = interval(n1, k1), interval(n2, k2)
    return dict(counts=list(map(int, row)), feedback=interval(n, hits).tolist(),
                opening_log_test=.05*witness-.05**2*n/2,
                previous_swap=((a+b)/2).tolist(),
                feedback_on_returns=((a-b[::-1])/2).tolist())


def load(root, manifest, seed, name):
    key = run.key(seed, name)
    row = manifest[key]
    folder = root/'records'/key
    meta = json.loads((folder/'home.json').read_bytes())
    if (row['collider'] != booking.KERNEL or row['setting'] != asdict(run.CONDITIONS[name])
            or meta['seed'] != seed or row['seed'] != seed or meta['level'] != 2
            or row['strict'] != meta['strict_repairs']):
        raise ValueError('wrong preparation')
    return records.Panel(*clock_trial.read(root, key, row))


def read(root):
    manifest = json.loads((root/'manifest.json').read_bytes())
    if set(manifest) != {run.key(s, c) for s in run.SEEDS for c in run.CONDITIONS}:
        raise ValueError('incomplete panel')
    rows = {}
    for seed in run.SEEDS:
        panel = {k: load(root, manifest, seed, k) for k in run.CONDITIONS}
        rows[str(seed)] = dict(pair=records.pairs(panel), **{
            law: records.counts(panel[law+'-quiet']) for law in ('native', 'feedback')})
    stats = {}
    for law in ('native', 'feedback'):
        counts = np.sum([row[law] for row in rows.values()], axis=0)
        stats[law] = [summarize(r) for r in (*counts, counts.sum(axis=0))]
    marks = np.sum([row['pair']['marks'] for row in rows.values()], axis=0)
    n, k = map(int, marks.sum(axis=0))
    return dict(manifest=booking.digest(root/'manifest.json'), rows=rows,
                quiet=stats, pulse=dict(marks=marks.tolist(),
                    expected=float(2*ndtr(sqrt(S))-1),
                    interval=list(binomtest(k, n).proportion_ci())))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = read(args.root)
    args.output.write_bytes((json.dumps(result, indent=2, allow_nan=False)+'\n').encode())
    print(result['quiet'], result['pulse'])
