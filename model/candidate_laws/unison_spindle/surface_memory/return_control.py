"""Reproduce the two exploratory counts and check the sensitivity of the held forecasts."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr
from scipy.stats import binom

from ...chime import sphere
from ...unison_loom import connection, reader
from ..registration import local_turn, split
from ..reunion_clocks import fresh as repeat
from . import first_bound, mirror, returns, score


def expected(prediction, actual, bit, region):
    """Probability of selecting the actual branch with new independent ring errors."""
    a, b = prediction[:, :len(actual), region]
    direction = (b-a)/2
    norm = np.linalg.norm(direction)
    if not norm:
        return float(bit == 0)
    offset = actual[:, region]-(a+b)/2
    return ndtr((2*bit-1)*np.sum(direction*offset)/(np.sqrt(3)*norm))


def detection(probabilities):
    """Chance of clearing the fixed sign threshold on fresh ring errors."""
    p = np.asarray(probabilities)
    n = len(p)
    law = np.ones(1)
    for value in p:
        law = np.convolve(law, [1-value, value])
    np.testing.assert_allclose(law.sum(), 1., atol=1.e-12, rtol=0.)
    # Include the unreachable threshold n+1 on an underpowered small panel.
    cutoff = next(k for k in range(n+2) if binom.sf(k-1, n, .5) <= .01/3)
    return dict(mean=float(p.sum()), variance=float(np.sum(p*(1-p))), count=n,
                threshold=cutoff, power=float(law[cutoff:].sum()))


def assess(root, keys, receipt, mode):
    pins = json.loads(receipt.read_bytes())['manifests']
    counts = np.zeros((3, 3))
    chances = [[] for _ in returns.TESTS]
    records = split.deliveries(root, keys=keys, manifests=pins)
    for i, (_, info, tape, _, _) in enumerate(records):
        if not i:
            geometry = returns.chart(info)
            if mode == 'noise':
                weights = first_bound.budgets(geometry, reader.layout(info))
            if mode == 'single':
                available = mirror.mirrors(info)
        grid = reader.layout(info)
        mesh = connection.Mesh(info)
        words = sphere._codes(info).reshape(grid.n, -1, 3)
        ledger = mirror.gains(grid, words)
        if not len(ledger):
            continue
        initial = tape['lo'][0]-tape['hi'][0]
        if mode == 'single':
            q = mirror.select(info, tape, available)
            if q is None:
                continue
            bit = int(tape['lo'][q.t, q.e] > tape['hi'][q.t, q.e])
            groups = {q.t:returns.Group(np.array([q.e]), np.array([bit]))}
            lags = 12
        elif mode == 'group':
            groups = returns.select(info, tape, grid, words, times=(1, 15, 29, 43))
            lags = 5
        else:
            groups = returns.select(info, tape, grid, words)
            lags = returns.LAGS
            # The full drive is used only for the noise diagnostic, never to guess a sign.
            end = returns.TIMES[-1]+lags
            actual = mirror.field_means(grid, mesh, initial, [], [ledger[:end]])[0][0]
        for t, group in groups.items():
            if isinstance(group, str) or len(ledger) <= t+2:
                continue
            choices = group.alternatives(ledger[t:t+2], lags)
            mean = mirror.field_means(grid, mesh, initial, ledger[:t], choices)[0]
            outside, distant = geometry.regions(grid, group.seams)
            y = tape['rate'][t+2:t+lags+1]
            bit = group.bits[0]
            if mode == 'noise':
                true = actual[t+1:t+1+len(y)]
                np.testing.assert_allclose(true[0], mean[bit, 1], atol=1.e-10, rtol=0.)
                actual_gap = np.linalg.norm((mean[1, 1]-mean[0, 1])[outside])/(2*np.sqrt(3))
                if actual_gap > first_bound.separation(geometry, grid, weights, group.seams):
                    raise ValueError('first-opening ceiling exceeded')
                for j, (region, n) in enumerate(((outside, len(y)), (outside, 1),
                                                (distant, len(y)))):
                    p = expected(mean[:, 1:], true[:n], bit, region)
                    chances[j].append(p)
            else:
                for j, sign in enumerate(returns.grade(mean, y, outside, distant)):
                    counts[j] += [int(sign > 0) == bit, sign == 0, 1]
    if mode == 'noise':
        return {key:detection(p) for key, p in zip(returns.TESTS, chances, strict=True)}
    return counts


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--pilots', nargs=3, type=Path, metavar=('SURFACE', 'LOCAL', 'REUNION'))
    args = parser.parse_args()
    print('Sensitivity with fresh ring errors')
    print(assess(args.root, returns.KEYS, returns.RECEIPT, 'noise'))
    if args.pilots:
        first, local, reunion = args.pilots
        print('Pilot hits, ties and count')
        print(assess(first, score.KEYS, score.RECEIPT, 'group'))
        base = returns.RECEIPT.parents[1]
        a = assess(local, local_turn.KEYS, base/'registration/local_turn.json', 'single')
        b = assess(reunion, repeat.KEYS, base/'reunion_clocks/repeat.json', 'single')
        print(a+b)
