"""Compare moving Loom signs with noisy electric integrals. See METER_HAND.md."""
import json
from typing import NamedTuple

import numpy as np
from scipy.sparse import csr_matrix

from . import balance, charge_clock, reader
from .latency import packet
from .law import HERE, BOOKINGS
from .load_signal import Visits
from .score import WINDOW


# Relative phase per unit of electric signal at Loom's drift, and the variance
# of the phase contribution from one closing and the next opening average.
STEP = 5/18
NOISE = STEP**2/(2*balance.S)
LIMIT = np.log(2000.)+1.e-7


class Sample(NamedTuple):
    age: np.ndarray
    centered: np.ndarray
    cross: np.ndarray
    guide: np.ndarray
    reading: np.ndarray
    variance: np.ndarray
    rowsum: np.ndarray
    reference: np.ndarray


def routes(visits, signs):
    """Signed path per sign. Relabel each visited edge by the hand at departure."""
    rows, cols, values = [], [], []
    at = np.arange(visits.n)
    for t in range(int(signs['write'].max())):
        at[:] = np.arange(visits.n)
        events = []
        for j in range(visits.M):
            u, v, new, *_ = visits.raw[t*visits.M+j]
            if new != u and (u+v) % 2:
                a, b = visits.pair[j]
                events.append((at[a], at[b], visits.edge[j]))
                at[a], at[b] = at[b], at[a]
        use = np.flatnonzero(signs['write'] == t+1)
        if not np.array_equal(at[signs['end'][use]], signs['origin'][use]):
            raise ValueError('inconsistent path')
        location = dict(zip(signs['origin'][use], use, strict=True))
        for a, b, edge in events:
            rows.extend([location[a], location[b]])
            cols.extend([edge, edge])
            values.extend([1., -1.])
    paths = csr_matrix((values, (rows, cols)), shape=(len(signs), visits.M))
    if not np.array_equal(paths.getnnz(axis=1), signs['hops']):
        raise ValueError('lost a crossing')
    return paths


def integral(paths, t, readings):
    """Sum preceding electric reports. Exclude the kick on the firing write."""
    totals = np.vstack([np.zeros((1, readings.shape[1])), readings.cumsum(axis=0)])
    i, j = paths.nonzero()
    return STEP*np.bincount(i, weights=paths.data*totals[t[i], j], minlength=len(t))


def shared(paths, t):
    """Weighted row sums of absolute read overlaps before projecting the electric noises."""
    i, j = paths.nonzero()
    counts = np.zeros((int(t.max())+1, paths.shape[1]))
    weight = 1/(t+1.)
    np.add.at(counts, (t[i], j), weight[i])
    # For endpoints t,u the number of common readings is min(t,u).
    before = counts[::-1].cumsum(axis=0)[::-1]
    before[0] = 0
    total = before.cumsum(axis=0)[t[i], j]
    return NOISE*np.bincount(i, weights=total, minlength=len(t))/weight


def smooth(paths, t, f, y, z, B):
    """Minimum variance linear unbiased estimates using both electric and loop reports."""
    n = int(t.max())
    # Remove the known transfers. Each remaining mode has a noisy value and
    # a separate noisy increment, starting from zero.
    U, s, _ = np.linalg.svd(B, full_matrices=False)
    if s[-1] > 1.e-10 or s[-2] < 1.e-6:
        raise ValueError('unexpected ring dependence')
    U, s = U[:, :-1], s[:-1]
    delta = np.eye(n)-np.eye(n, k=-1)
    w = 2*balance.S
    v = balance.S/(balance.ALPHA*(reader.H*s)**2)
    normal = w*np.eye(n)+v[:, None, None]*(delta.T @ delta)
    cov = np.linalg.inv(normal)
    integrated = np.cumsum(f[:n], axis=0)
    measured = (y[:n]-integrated) @ U
    change = -reader.H*z[:n] @ B.T @ U
    rhs = w*measured+delta.T @ (change*v)
    modes = np.einsum('vij,jv->iv', cov, rhs)
    estimate = integrated+modes @ U.T
    result = integral(paths, t, estimate)
    # Map each mode covariance to the variance of a prefix sum on this path.
    L = np.tri(n+1, n, k=-1)
    interval = np.einsum('ti,vij,tj->tv', L, cov, L)
    variance = STEP**2*((paths @ U)**2*interval[t]).sum(axis=1)
    return result, variance


def sample(key, ref, mode='balanced', survivors=False, reverse=False):
    info, tape, signs, f, o, c, loops, B = packet(key)
    hands, _ = charge_clock.read(key, WINDOW)
    paths = routes(Visits(key, reverse=reverse), hands)
    if survivors:
        paths = paths[hands['survived']]
        hands = hands[hands['survived']]
    t = hands['write']-1
    # Calibration uses no central meter values or disclosed signs.
    diff = tape['lo']-tape['hi']
    field = reader.replay(info, dict(lo=diff/2, hi=-diff/2), signs != 0, stop=WINDOW)
    guide = integral(paths, t, field['electric'])
    cross = hands['cross']*np.exp(1j*guide)
    reference = (hands['cross']*np.exp(-1j*ref*hands['age'])).real
    y = (c[:-1]+o[1:])/2
    norm = hands['hops'].astype(float)
    if mode in ('balanced', 'charge', 'joint', 'rings'):
        D = balance.design(info)[0][:-1]
        cut = D.T @ np.linalg.solve(D @ D.T, D)
        charge = integral(paths, t, f.cumsum(axis=0) @ cut)
    else:
        raise ValueError('unknown electric instrument')
    if mode == 'balanced':
        norm -= np.array(paths.multiply(paths @ cut).sum(axis=1)).ravel()
        variance = NOISE*t*norm
        reading = charge+integral(paths, t, y-y @ cut)
    elif mode == 'charge':
        reading = guide = charge
        variance = np.zeros(len(t))
    else:
        reading, variance = smooth(paths, t, f, y, loops, B)
        if mode == 'rings':
            reading = reading-charge
            guide = guide-charge
    return Sample(hands['age'], hands['plus']-hands['offset'], cross, guide, reading,
                  variance, shared(paths, t) if mode != 'charge' else np.zeros(len(t)),
                  reference)


def pool(parts):
    return Sample(*(np.concatenate(x) for x in zip(*parts, strict=True)))


def bound(data, boxes):
    """Lower bound log evidence for each box with a fixed bet selected at its centre."""
    age, outcome, z, guide, reading, v, r, reference = data
    theta, k, dt, dk = boxes.T[:, :, None]
    prior = z*np.exp(-1j*(theta*age+k*guide))
    power = .5*k**2*v
    variance = .25+k**2*r*abs(z)**2*np.exp(2*power)
    bet = (reference-prior.real)/variance
    meter = z*np.exp(power-1j*(theta*age+k*reading))
    value = (bet*(outcome-meter.real)-.5*variance*bet**2).sum(1)
    # Tangent plane of the meter term. Bound the Taylor remainder along
    # the whole segment to each point of the rectangle.
    high = abs(k)+dk
    maximum = np.exp(.5*high**2*v)
    scale = dt*age+dk*(abs(reading)+high*v)
    error = .5*(abs(bet)*abs(z)*maximum*(scale**2+dk**2*v)).sum(1)
    slope = (bet*(v*k*meter.real+reading*meter.imag)).sum(1)
    loss = dt[:, 0]*abs((bet*age*meter.imag).sum(1))+dk[:, 0]*abs(slope)
    large = .25+high**2*r*abs(z)**2*maximum**2
    return value, value-loss-error-.5*((large-variance)*bet**2).sum(1)


def profile(data, depth=6):
    """Enclose retained coordinates, splitting only cells that could extend them."""
    count = np.array([16, 24])
    widths = np.array([np.pi, 3.])/count
    centres = (np.indices(count).reshape(2, -1).T+.5)*2*widths-[0., 3.]
    boxes = np.column_stack([centres, np.broadcast_to(widths, centres.shape)])
    low, high = np.full(2, np.inf), np.full(2, -np.inf)
    for level in range(depth+1):
        centre, lower = np.hstack([bound(data, boxes[k:k+48]) for k in range(0, len(boxes), 48)])
        if not np.isfinite(lower).all():
            raise ArithmeticError('nonfinite evidence')
        inside = boxes[centre < LIMIT-2.e-7, :2]
        if len(inside):
            low = np.minimum(low, inside.min(0))
            high = np.maximum(high, inside.max(0))
        c, w = np.split(boxes, 2, axis=1)
        use = (lower < LIMIT) & np.any((c-w < low) | (c+w > high), axis=1)
        if not use.any():
            break
        if level == depth:
            low = np.minimum(low, (c-w)[use].min(0))
            high = np.maximum(high, (c+w)[use].max(0))
        else:
            half = w[use]/2
            boxes = np.vstack([np.column_stack([c[use]+half*s, half])
                               for s in [(-1,-1), (-1,1), (1,-1), (1,1)]])
    if not np.isfinite(low).all():
        return None
    return np.column_stack([low, high]).tolist()


def run():
    keys = [f'L{l}-{s}' for l, s in BOOKINGS if l == 2]
    ref = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    result = {}
    for mode in ('balanced', 'charge', 'joint', 'rings'):
        parts = {k: sample(k, ref, mode) for k in keys}
        result[mode] = profile(pool(parts.values()))
        if mode != 'balanced':
            rest = [p for k, p in parts.items() if k != 'L2-6093']
            result[mode+'_shorter'] = profile(pool(rest))
        if mode == 'joint':
            result['surviving'] = profile(pool([sample(k, ref, mode, True) for k in keys]))
    return result


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
