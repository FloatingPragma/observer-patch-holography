"""Audit only. The detector noise stream is unavailable to either receiver."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..registration import local_turn, split
from ..reunion_clocks import fresh as repeat
from . import mirror, offset, reflections


def errors(info, tape, seed):
    """Match the four detector error streams after the initial loads and ballots."""
    n = len(info['faces'])
    rng = np.random.default_rng(seed)
    loads = np.array([0, 1, 1, 1, 1, 1, 2])[rng.integers(7, size=n)]
    np.testing.assert_array_equal(loads, info['initial_loads'])
    np.testing.assert_array_equal(rng.permutation(n), info['ballots'])
    p, e = tape['lo'].shape
    g = tape['rate'].shape[1]
    block = rng.normal(size=(p, 3*e+4*g))
    low = block[:, :e]*np.sqrt(6)
    high = block[:, e:2*e]*np.sqrt(6)
    loops = block[:, 2*e:-e].reshape((p, g, 4))/np.sqrt(1/3)
    close = block[:, -e:]/np.sqrt(1/3)
    middle = tape['lo']-low
    np.testing.assert_allclose(middle, tape['hi']-high, atol=2.e-13, rtol=0.)
    np.testing.assert_allclose(middle[1:], (tape['close']-close)[:-1], atol=2.e-13, rtol=0.)
    return (low+high)/2, (2*loops[:, :, 1]-3*loops[:, :, 3])/5


def diagnose(root):
    panel = json.loads(reflections.RECEIPT.read_bytes())
    totals = np.zeros((5, 2))
    peak = 0.
    records = split.deliveries(root, keys=reflections.KEYS, manifests=panel['manifests'])
    for i, (key, info, tape, _, _) in enumerate(records):
        if not i:
            available = mirror.mirrors(info)
            force = offset.impulse(info)
        q = mirror.select(info, tape, available)
        if q is None:
            continue
        mu, ring = errors(info, tape, int(key.split('-')[1]))
        opening = (tape['lo']+tape['hi'])/2-mu
        y = tape['rate']
        clean = (2*y[:, :, 1]-3*y[:, :, 3])/5-ring
        ledger = q.ledger.copy()
        if panel['records'][key]['sign'] == 1:
            ledger[q.t:q.t+2, q.e] += [1, -1]
        residual = np.diff(opening, axis=0)-ledger[:-1]-clean[:-1]@force.T
        peak = max(peak, abs(residual).max())
        close = tape['close'][q.t-1:-1]
        w = close[4:]-close[:-4]-offset.windows(q.ledger[q.t:-1])
        view = available[q.e].electric
        w = view.split(w[..., None])[1][..., 0]
        w[:, view.distance < 7] = 0
        p = np.arange(2, len(w)-2)
        direct = (mu[4:]-mu[:-4])[q.t:]
        loops = offset.windows(ring[q.t:-1])@force.T
        for k, r in enumerate(offset.SHIFTS):
            totals[k] += [np.sum(w[p+r]*direct[p]), -np.sum(w[p+r]*loops[p])]
    vals = np.array(json.loads(offset.RECEIPT.read_bytes())['products'])
    np.testing.assert_allclose(totals.sum(axis=1), vals[:, 0]-vals[:, 3], atol=1.e-7, rtol=0.)
    return peak, totals


def earlier(root, keys, receipt):
    pins = json.loads((reflections.RECEIPT.parents[1]/receipt).read_bytes())['manifests']
    total = np.zeros((5, 8))
    counts = []
    for i, (_, info, tape, _, _) in enumerate(split.deliveries(root, keys=keys, manifests=pins)):
        if not i:
            available = mirror.mirrors(info)
            force = offset.impulse(info)
        q = mirror.select(info, tape, available)
        if q is None:
            counts.append(0)
            continue
        n, v = offset.products(tape, q, available[q.e].electric, force)
        counts.append(n)
        total += v
    print(root, sum(counts), counts.count(0), offset.limits(total))
    return total


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--earlier', type=Path, nargs=2, metavar=('LOCAL', 'REUNION'))
    args = parser.parse_args()
    print(diagnose(args.root))
    if args.earlier:
        a = earlier(args.earlier[0], local_turn.KEYS, 'registration/local_turn.json')
        b = earlier(args.earlier[1], repeat.KEYS, 'reunion_clocks/repeat.json')
        print(offset.limits(a+b))
