"""Measure the loop impulse in equal parts of each settlement, without a clock."""
import argparse
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

from ...unison_loom import balance
from .. import clock_trial, trial_booking
from ..registration import split
from . import booking, extra, impulse, report


def thirds(count):
    n = count//3
    if not n:
        raise ValueError('too few reports')
    return {key:slice(a, a+n) for key, a in
            [('first', 0), ('middle', (count-n)//2), ('last', count-n)]}


@lru_cache(maxsize=64)
def differences(n):
    """Whiten differences of electric readings, averaging two copies inside."""
    delta = np.diff(np.eye(n+1), axis=0)
    v = np.ones(n+1)
    v[1:-1] = .5
    cov = (delta*v)@delta.T
    vals, vectors = np.linalg.eigh(cov)
    return vectors.T, 1/np.sqrt(vals[:, None])


def pairs(opening, closing, loop, flux, singular, single):
    """Y and X have unit noise on the nonzero singular directions."""
    u, d, vt = singular
    if single:
        electric = opening-closing
        factor = np.sqrt(.5)
    else:
        p = np.vstack([opening[0], (closing[:-1]+opening[1:])/2, closing[-1]])
        q, factor = differences(len(loop))
        electric = q@(-np.diff(p, axis=0))
        flux = q@flux
        loop = q@loop
    # The final columns are orthogonal to the loop force.
    y = (electric@u)*factor*np.sqrt(balance.S)
    f = (flux@u)*factor*np.sqrt(balance.S)
    x = np.zeros_like(y)
    x[:, :len(d)] = (loop@vt.T)*np.sqrt(balance.S/balance.ALPHA)
    s = np.zeros_like(y)
    s[:, :len(d)] = d*factor*np.sqrt(balance.ALPHA)
    return x, y, s, f


def remove(value, f):
    """Orthogonal projection off one transfer direction per temporal row."""
    size = np.sum(f*f, axis=1, keepdims=True)
    along = np.sum(value*f, axis=1, keepdims=True)/np.where(size > 0., size, 1.)
    return value-along*f


def contrast(x, y, s, f):
    """At b the projected direction is u+bv, independent of Y-bsX."""
    weight = s/(1+s*s)**2
    u = remove(weight*x, f)
    v = remove(weight*s*y, f)
    z = s*x
    num = np.array([np.sum(a) for a in (u*y, v*y-u*z, -v*z)])
    var = np.array([np.sum(a) for a in (
        u*u, 2*u*v, v*v+s*s*u*u, 2*s*s*u*v, s*s*v*v)])
    return num, var


def transfer(y, f, rank):
    """Independent of all loop means, assuming one transfer gain in the group."""
    field = y[:, rank:]
    source = f[:, rank:]
    return np.array([-np.sum(field*source), np.sum(source*source)])


def basis(matrix):
    u, d, vt = np.linalg.svd(matrix, full_matrices=True)
    if d[-1] > 1.e-10 or d[-2] < 1.e-10:
        raise ValueError('unexpected circulation rank')
    return u, d[:-1], vt[:-1]


def measure(records):
    accum = defaultdict(list)
    counts, total, seen = [], 0, set()
    for key, info, tape, signs in records:
        if key in seen or info['level'] != 2:
            raise ValueError('different or repeated sphere')
        _, _, flux, _, _, _, opening, closing, loop, matrix = balance.observations(
            info, tape, signs)
        if matrix.shape != (480, 162) or len(opening) != info['passes']:
            raise ValueError('incomplete L2 records')
        total += len(opening)
        counts.append(len(opening)//3)
        singular = basis(matrix)
        rank = len(singular[1])
        seen.add(key)
        for period, where in thirds(len(opening)).items():
            for single, method in [(False, 'combined'), (True, 'single')]:
                x, y, s, f = pairs(opening[where], closing[where], loop[where],
                                   flux[where], singular, single)
                accum[period, method].append(contrast(x, y, s, f))
                if not single:
                    accum[period, 'transfer'].append(transfer(y, f, rank))
    rows = {}
    for period in ('first', 'middle', 'last'):
        row = {}
        for method in ('combined', 'single'):
            num, var = map(sum, zip(*accum[period, method], strict=True))
            row[method] = dict(intervals=impulse.interval(num, var),
                               at_one=impulse.score(num, var, 1.),
                               zero=impulse.score(num, var, 0.))
        n, v = sum(accum[period, 'transfer'])
        if v <= 0.:
            raise ValueError('no independent transfer')
        radius = impulse.LIMIT/np.sqrt(v)
        row['transfer'] = dict(intervals=[[n/v-radius, n/v+radius]], at_one=(n-v)/np.sqrt(v))
        rows[period] = row
    return dict(preparations=len(counts), reports=total, each=sum(counts),
                omitted=total-3*sum(counts), tests=rows)


def additional(root, pin):
    path = root/'manifest.json'
    if trial_booking.digest(path) != pin:
        raise ValueError('different additional settlements')
    book = json.loads(path.read_bytes())
    if list(book) != extra.KEYS:
        raise ValueError('different additional bookings')
    for key, row in book.items():
        yield key, *clock_trial.read(root, key, row)


def evaluate(root, other):
    pins = json.loads(Path(report.__file__).with_suffix('.json').read_bytes())['manifests']
    pin = json.loads(Path(extra.__file__).with_suffix('.json').read_bytes())['manifest']
    records = split.deliveries(root, keys=booking.KEYS, manifests=pins)
    return dict(limit=float(impulse.LIMIT), paired=measure(r[:4] for r in records),
                additional=measure(additional(other, pin)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paired', type=Path)
    parser.add_argument('additional', type=Path)
    args = parser.parse_args()
    print(json.dumps(evaluate(args.paired, args.additional), indent=2, allow_nan=False))
