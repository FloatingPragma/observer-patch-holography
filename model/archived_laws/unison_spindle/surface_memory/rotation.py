"""Check both signs of each oscillating component on the same held modes."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np

from .. import trial_booking as booking
from ..paired_signals.standalone import KERNEL
from ..registration import fresh, split
from .forecast import predict
from .reports import ALPHA, CUT, H, S, loops, prefix, transfers
from .score import RECEIPT as CALIBRATION, KEYS as FIRST_KEYS

KEYS = [f'L2-{seed}' for seed in range(1442093, 1538093, 1000)]
RECEIPT = Path(__file__).with_name('rotation.json')
QUARTERS = np.arange(1, 5)[:, None]/4
SIDES = NormalDist().inv_cdf(1-.01/8)
TWO_SIDED = NormalDist().inv_cdf(1-.01/16)


@dataclass(frozen=True)
class Turn:
    rows: np.ndarray
    corners: np.ndarray
    k: np.ndarray
    x: np.ndarray
    p: np.ndarray
    direct: np.ndarray
    reverse: np.ndarray
    loop: np.ndarray
    electric: np.ndarray


def read(info, tape):
    n = len(tape['rate'])
    audit = dict(writes=n, eligible=0, complete=0)
    if n < CUT:
        return None, dict(audit, status='short')
    data = prefix(info, tape)
    f = predict(data)
    if f is None:
        return None, dict(audit, status='calibration')
    eligible = (f.period >= 8) & (f.period <= CUT)
    cols = np.flatnonzero(eligible & (np.ceil(f.period)+CUT < n))
    audit.update(eligible=int(eligible.sum()), complete=len(cols))
    if not len(cols):
        return None, dict(audit, status='no complete turn')

    rows = np.ceil(QUARTERS*f.period[cols]).astype(int)-1
    if np.any(np.diff(rows, axis=0) < 2) or np.any(rows < 1):
        raise ValueError('electric readings overlap')
    basis = data.basis
    k = basis.k[cols]
    span = slice(CUT, min(n-1, 2*CUT))
    opening = (tape['lo']+tape['hi'])/2
    paired = (opening[1:]+tape['close'][:-1])/2
    change = np.diff(paired, axis=0)[CUT-1:span.stop-1]
    drive = transfers(info, span, basis)
    electric = (drive-change@basis.seams)/(H*basis.k)
    loop = loops(tape['rate'][span], basis)
    return Turn(rows, basis.corners[:, cols], k, f.held[cols], f.electric[cols],
                f.direct[rows, cols], f.reversed_p[rows, cols],
                loop[rows, cols], electric[rows, cols]), dict(audit, status='scored')


def variance(turn, weights):
    """Combine the coefficients of each independent detector before squaring."""
    rows = turn.rows
    total = np.zeros((CUT, len(turn.corners)))
    for t in np.unique(rows):
        cols = np.any(rows == t, axis=0)
        by_column = np.sum(weights*(rows == t), axis=0)
        total[t] = turn.corners[:, cols]@by_column[cols]
    # The seam columns are orthonormal. Within each column distinct targets
    # are separated by two or more, so no difference reuses a component.
    return np.array([ALPHA*np.sum(total**2), np.sum((weights/(H*turn.k))**2)])/S


def slopes(turns, j):
    """Partial regression on one signed component, projecting away the other."""
    sign = 1 if j in (0, 3) else -1
    rows = []
    predictors = []
    for t in turns:
        a, b = (t.p, t.x) if j % 2 == 0 else (t.x, t.p)
        x = sign*a
        y = np.stack([t.loop[j], t.electric[j]])
        rows.append([x@x, x@b, b@b, *(y@x), *(y@b)])
        predictors.append((x, b))
    if not rows:
        return None

    def residual(products):
        aa, ab, bb, *values = products
        scale = ab/bb if bb > 0 else 0.
        norm = aa-ab*scale
        return norm, scale, np.array(values[:2])-scale*np.array(values[2:])

    total = np.sum(rows, axis=0)
    norm, scale, num = residual(total)
    if norm <= 1.e-12:
        return None
    var = np.zeros(2)
    for t, (x, b) in zip(turns, predictors, strict=True):
        weights = np.zeros_like(t.loop)
        weights[j] = x-scale*b
        var += variance(t, weights)
    omitted = []
    for row in rows:
        length, _, value = residual(total-row)
        if length > 1.e-12:
            omitted.append(value/length)
    return dict(slope=(num/norm).tolist(), lower=((num-SIDES*np.sqrt(var))/norm).tolist(),
                omit_min=np.min(omitted, axis=0).tolist() if len(omitted) == len(rows) else None,
                omit_max=np.max(omitted, axis=0).tolist() if len(omitted) == len(rows) else None)


def losses(turns):
    tests = ('zero', 'constant', 'reverse', 'final_zero')
    advantage = np.zeros((4, 2))
    var = np.zeros_like(advantage)
    for t in turns:
        a = np.exp(-QUARTERS)*t.direct
        for i, b in enumerate((0., t.x, np.exp(-QUARTERS)*t.reverse, 0.)):
            delta = a-b
            if i == 3:
                delta[:3] = 0.
            advantage[i] += [np.sum(delta*(2*y-a-b)) for y in (t.loop, t.electric)]
            var[i] += variance(t, 2*delta)
    return {name:dict(advantage=advantage[i].tolist(),
                      radius=(TWO_SIDED*np.sqrt(var[i])).tolist()) for i, name in enumerate(tests)}


def run(root, pins):
    turns, records = [], {}
    for key, info, tape, _, _ in split.deliveries(root, keys=KEYS, manifests=pins):
        turn, records[key] = read(info, tape)
        if turn is not None:
            turns.append(turn)
    return dict(kernel=KERNEL, manifests=pins, meters=['loop', 'electric'],
                starts=len(turns), modes=sum(len(t.k) for t in turns),
                quarters=[slopes(turns, j) for j in range(4)],
                tests=losses(turns), records=records)


def calibrate(root):
    """Reproduce the exploratory scale choice on the first, broader panel."""
    pins = json.loads(CALIBRATION.read_bytes())['manifests']
    power, products = np.zeros(4), np.zeros((2, 4))
    for _, info, tape, _, _ in split.deliveries(root, keys=FIRST_KEYS, manifests=pins):
        n = len(tape['rate'])
        if n <= CUT:
            continue
        data = prefix(info, tape)
        f = predict(data)
        if f is None:
            continue
        basis = data.basis
        span = slice(CUT, 2*CUT)
        opening = (tape['lo'][span]+tape['hi'][span])/2
        y = ((opening-tape['close'][span])@basis.seams+transfers(info, span, basis))/(H*basis.k)
        g = loops(tape['rate'][span], basis)
        for j, lag in enumerate(np.ceil(QUARTERS*f.period)):
            cols = np.flatnonzero((lag <= n-CUT) & (f.period <= CUT))
            rows = lag[cols].astype(int)-1
            a = f.direct[rows, cols]
            power[j] += a@a
            products[:, j] += [a@g[rows, cols], a@y[rows, cols]]
    return (products/power).tolist()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    options = parser.add_mutually_exclusive_group()
    options.add_argument('--calibrate', action='store_true')
    options.add_argument('--register', action='store_true')
    args = parser.parse_args()
    if args.generate:
        fresh.generate(args.root, args.generate, FIRST_KEYS if args.calibrate else KEYS)
    if args.calibrate:
        print(calibrate(args.root))
    else:
        if args.register:
            pins = {a:booking.digest(args.root/a/'manifest.json') for a in fresh.ARMS}
        else:
            pins = json.loads(RECEIPT.read_bytes())['manifests']
        results = run(args.root, pins)
        if args.register:
            with RECEIPT.open('x', encoding='utf8', newline='\n') as out:
                json.dump(results, out, allow_nan=False, indent=2)
                out.write('\n')
        print(json.dumps({k:v for k, v in results.items() if k != 'records'},
                         indent=2, allow_nan=False))
