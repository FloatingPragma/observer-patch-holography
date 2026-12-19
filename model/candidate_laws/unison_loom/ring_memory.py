"""Instantaneous return currents and local histories on Loom. See RING_MEMORY.md."""
import json

import numpy as np
from scipy.sparse.csgraph import shortest_path

from . import balance, charge_clock, clock_fit, meter_hand, reader
from .latency import packet
from .law import HERE, BOOKINGS
from .load_signal import Visits
from .score import WINDOW


def projector(C, modulus=1_000_003):
    """Certify nonzero entries of the rational circulation projector by reduction."""
    if not 1 < modulus <= 1_000_003 or C.shape[1] > 1000 or np.max(abs(C)) != 1:
        raise ValueError('outside the integer product bound')
    U = C[:, :-1].astype(np.int64)
    rows = np.column_stack([U.T @ U, U.T]) % modulus
    for i in range(len(rows)):
        pivot = rows[i]*pow(int(rows[i, i]), -1, modulus) % modulus
        rows = (rows-rows[:, i, None]*pivot) % modulus
        rows[i] = pivot
    if not np.array_equal(rows[:, :len(rows)], np.eye(len(rows))):
        raise ArithmeticError('singular reduction')
    return (U @ rows[:, len(rows):]) % modulus


def reach(info):
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    if C.shape[1]-1 != len(C)-len(D)+1:
        raise ValueError('unexpected cycle rank')
    dist = shortest_path((abs(C) @ abs(C).T) > 0, unweighted=True)
    mask = projector(C) != 0
    far = (mask*dist).max(axis=1)
    if np.any(far != dist.max(axis=1)):
        raise ArithmeticError('missing a witness at largest distance')
    return dict(nonzero=np.unique(mask.sum(axis=1), return_counts=True)[0].tolist(),
                far={int(r): int((far == r).sum()) for r in np.unique(far)})


def local(f, z, B):
    """Cumulative transfer and adjacent loop contribution at the close of each write."""
    direct = f.cumsum(axis=0).cumsum(axis=0)
    memory = z.cumsum(axis=0).cumsum(axis=0)
    return meter_hand.STEP*direct, -meter_hand.STEP*reader.H*memory @ B.T


def readings(key):
    info, tape, signs, f, o, c, z, B = packet(key)
    hands, _ = charge_clock.read(key, WINDOW)
    paths = meter_hand.routes(Visits(key), hands)
    keep = (hands['write'] > 1) & (hands['hops'] == 1)
    hands = hands[keep]
    i, edges = paths[keep].nonzero()
    if not np.array_equal(i, np.arange(len(hands))):
        raise ValueError('need one crossing per hand')
    t = hands['write']-1
    direction = paths[keep].data
    def before(values):
        return direction*values[t-1, edges]
    e = (c[:-1]+o[1:])/2
    measured = before(meter_hand.STEP*e.cumsum(axis=0))
    direct, memory = local(f, z, B)
    source = before(direct)
    loop = source+before(memory)
    v = meter_hand.NOISE*t
    w = ((meter_hand.STEP*reader.H)**2*(B**2).sum(axis=1)[edges] *
         balance.ALPHA/balance.S*t*(t+1)*(2*t+1)/6)
    # Strip the post-initialization central turn from the calibrated coefficient.
    diff = tape['lo']-tape['hi']
    field = reader.replay(info, dict(lo=diff/2, hi=-diff/2), signs != 0, stop=WINDOW)
    guide = before(meter_hand.STEP*field['electric'].cumsum(axis=0))
    bare = hands['cross']*np.exp(1j*guide)
    return hands, dict(electric=bare*np.exp(-1j*measured-v/2),
                       loops=bare*np.exp(-1j*loop-w/2), transfers=bare*np.exp(-1j*source),
                       frozen=bare)


def compare(parts, ref, survivors):
    d = np.concatenate([hands for hands, _ in parts])
    keep = d['survived'] if survivors else np.ones(len(d), bool)
    data = d[keep]
    forecasts, controls = {}, {}
    for key in parts[0][1]:
        data['cross'] = np.concatenate([x[key] for _, x in parts])[keep]
        if key in ('electric', 'loops'):
            forecasts[key] = clock_fit.score(data, ref)
        else:
            # One angular grid for the common clock. Grouping by age avoids
            # evaluating a separate exponential on every observation per bin.
            grid = 4096
            upper = np.zeros(grid)
            half = np.pi/grid
            for age in np.unique(data['age']):
                subset = data[data['age'] == age]
                _, base, slope, scale = charge_clock.derivatives(subset, grid)
                indices = age*np.arange(grid) % grid
                upper += (base+half*age*abs(slope)+.5*(half*age)**2*scale)[indices]
            controls[key] = upper.max()+1.e-7
    return dict(n=len(data), lower_gain={name: {k: float(v-u) for k, u in controls.items()}
                                       for name, v in forecasts.items()})


def run():
    graphs = {key: reach(packet(key)[0]) for key in ('L1-6092', 'L2-6093')}
    parts = [readings(f'L{l}-{s}') for l, s in BOOKINGS if l == 2]
    ref = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    return dict(graphs=graphs, all=compare(parts, ref, False), surviving=compare(parts, ref, True))


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
