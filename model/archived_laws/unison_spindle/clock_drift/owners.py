"""Can a late owner distinguish earlier turns with an unknown later phase?"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from ...unison_loom import seal_clock
from .. import clock, clock_trial as trial
from . import instruments, read

CELLS = 2048
HALF = np.pi/CELLS
ANGLES = HALF*(1+2*np.arange(CELLS))


def proposal(a, c, target):
    """Aim for the closest reference probabilities. The support cost certifies the test."""
    terms = np.stack([c.real, c.imag])
    def value(x):
        q = a+x@terms
        safe = np.clip(q, 1.e-10, 1-1.e-10)
        value = -np.sum(target*np.log(safe)+(1-target)*np.log1p(-safe))
        return value, terms@((safe-target)/(safe*(1-safe)))
    sol = minimize(value, np.zeros(2), jac=True, method='SLSQP',
                   constraints=dict(type='ineq', fun=lambda x: 1-x@x, jac=lambda x: -2*x),
                   options={'ftol': 1.e-11, 'maxiter': 80})
    x = sol.x if sol.success else np.zeros(2)
    return np.clip(a+x@terms, 1.e-8, 1-1.e-8)


def prepare(a, c, age, delay, turns):
    """No outcome enters. The nuisance is any suffix rotation per delay group."""
    t = clock.LOW
    target = np.clip(a+(c*np.exp(-1j*t*(age+delay))).real, 0., 1.)
    q = np.empty_like(a)
    for lag in np.unique(delay):
        keep = delay == lag
        q[keep] = proposal(a[keep], c[keep], target[keep])
    w = (target-q)/(q*(1-q))
    # |exp(-i phi)-1| <= |phi|. This also covers nonuniform slow turns.
    cost = sum(abs(np.sum((w*c)[delay == lag])) for lag in np.unique(delay))
    cost += w@(a-q)
    price = np.sum(abs(w*c)*turns)
    return target, q, float(cost+1.e-8), float(price)


def evaluate(plan, plus):
    p, q, cost, price = plan
    factor = np.where(plus, p/q, (1-p)/(1-q))
    if np.any(factor <= 0):
        raise ValueError('zero reference probability for an observed bit')
    return [len(p), float(np.log(factor).sum()-cost), price]


def scan(a, c, age, delay, turns, plus):
    """Test every cell of constant rotation, with free suffix phase per delay."""
    ref = np.clip(a+(c*np.exp(-1j*clock.LOW*(age+delay))).real, 0., 1.)
    scores = np.zeros(CELLS)
    for lag in np.unique(delay):
        i = delay == lag
        x, p, k = a[i, None], ref[i, None], turns[i, None]
        z = c[i, None]*np.exp(-1j*k*ANGLES)
        # A two-column ridge regression proposes a denominator for each
        # angle. No seal answers enter the regression or the support cost.
        u, v = z.real, z.imag
        uu, uv, vv = (u*u).sum(0)+1.e-6, (u*v).sum(0), (v*v).sum(0)+1.e-6
        du, dv = ((p-x)*u).sum(0), ((p-x)*v).sum(0)
        det = uu*vv-uv*uv
        s, t = (du*vv-dv*uv)/det, (dv*uu-du*uv)/det
        # Refine the direction using only the two predicted probabilities.
        # The final support cost allows imperfect convergence.
        for iteration in range(13):
            divisor = np.maximum(1., np.hypot(s, t))
            s, t = s/divisor, t/divisor
            q = np.clip(x+s*u+t*v, 1.e-7, 1-1.e-7)
            if iteration < 12:
                w = (p-q)/(q*(1-q))
                scale = ((p/q**2+(1-p)/(1-q)**2)*(u*u+v*v)).sum(0)
                s += (w*u).sum(0)/np.maximum(scale, 1.e-8)
                t += (w*v).sum(0)/np.maximum(scale, 1.e-8)
        w = (p-q)/(q*(1-q))
        cost = ((w*(x-q)).sum(0)+abs((w*z).sum(0))
                + HALF*abs((w*z*k).sum(0)) + .5*HALF**2*(abs(w*z)*k**2).sum(0))
        ratio = np.where(plus[i,None], p/q, (1-p)/(1-q))
        if np.any(ratio <= 0):
            raise ValueError('impossible reference outcome')
        scores += np.log(ratio).sum(0)-cost-1.e-7
    return scores


def cover(scores):
    ix = np.flatnonzero(scores <= np.log(1000))
    if not len(ix):
        raise ArithmeticError('lost the reference angle')
    return [[float(2*v[0]*HALF), float(2*(v[-1]+1)*HALF)]
            for v in np.split(ix, np.flatnonzero(np.diff(ix) > 1)+1)]


def one(info, tape, h, folder, digest):
    hops = seal_clock.distances(info['neighbors'])
    delay = 1+hops.max(axis=1)
    age, a, c = seal_clock.design(info, tape['lo']-tape['hi'], h != 0)
    reset = len(h)-age
    plans = []
    for start, end in [(s, s+instruments.WIDTH) for s in instruments.WINDOWS]+[(0, 30)]:
        use = (start <= reset) & (reset <= end)
        args = a[use], c[use], age[use], delay[use], end-reset[use]
        plans.append((use, args, prepare(*args)))
    with np.load(folder/'versions.npz', allow_pickle=False) as book:
        actual, bits = seal_clock.seal_bits(info, dict(book), digest, hops)
    np.testing.assert_array_equal(actual, delay)
    return ([evaluate(plan, bits[use] > 0) for use, _, plan in plans],
            np.asarray([scan(*args, bits[use] > 0) for use, args, _ in plans]))


FRESH = tuple(range(122093, 138093, 1000))


def report(fresh=None):
    base = trial.loom.HERE/'clock_replica' if fresh is None else fresh/'loom'
    digest = trial.booking.digest(base/'manifest.json')
    if fresh is None and digest != read.MANIFEST['loom']:
        raise ValueError('unexpected owner archive')
    book = json.loads((base/'manifest.json').read_bytes())
    seeds = trial.booking.SEEDS if fresh is None else FRESH
    if set(book) != {f'L2-{s}' for s in seeds}:
        raise ValueError('unexpected selection')
    rows = {}
    scans = []
    short = {}
    for key, row in book.items():
        home = json.loads((base/'records'/key/'home.json').read_bytes())
        if home['level'] != 2 or key != f"L2-{home['seed']}":
            raise ValueError('wrong preparation')
        info, tape, h = trial.read(base, key, row)
        if info['passes'] < 31:
            short[key] = info['passes']
            continue
        rows[key], scores = one(info, tape, h, base/'records'/key, row['receipts'][0]['active_sha256'])
        scans.append(scores)
    pooled = []
    for (n, score, price), result in zip(np.sum(list(rows.values()), axis=0),
                                         np.sum(scans, axis=0), strict=True):
        pooled.append(dict(owners=int(n), log_test=float(score), cost_per_radian=float(price),
                           angles=cover(result),
                           excluded_below=float(max(0, score-np.log(1000))/price)))
    return dict(manifest=digest, rows=rows, pooled=pooled, short=short)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--fresh', type=Path)
    parser.add_argument('--collider', type=Path)
    args = parser.parse_args()
    if args.collider:
        if not args.fresh:
            parser.error('specify --fresh for new runs')
        trial.booking.settle(args.fresh, args.collider, seeds=FRESH)
    result = report(args.fresh)
    args.output.write_bytes((json.dumps(result, indent=2, allow_nan=False)+'\n').encode())
    print(result['pooled'])
