"""Test a bound on moving clock rates without fixing the motion or the appointment times."""
import json

import numpy as np

from . import travel, travel_chart
from .travel import HERE, RATE, cf, ev


def sample(key):
    """Reuse the two verified journey placements, including the transport cutoff."""
    d, arrows, routes, _, _, rows = travel.prep(key)
    routes = routes[:len(rows)]
    T = len(d.stock)
    sites = travel.locations(key)
    other = np.array(json.loads((HERE/'travel_chart.json').read_bytes())[key]['sites'], np.int64)
    ev.certify(d, travel_chart.pairing(), sites)
    travel_chart.certify(d, other)
    a, b = sites/ev.UNIT, other/travel_chart.U
    i, j, _ = arrows.T
    age = rows['age']
    caps = {}
    lengths = []
    for p, label in [(a, 'original'), (b, 'fractional')]:
        size = np.linalg.norm(p[i, :3]-p[j, :3], axis=1)
        lengths.append(travel.sum_legs(np.broadcast_to(size, (T, len(size))), routes))
        for name, (q, first) in travel.CHARTS.items():
            if label == 'original':
                legs = travel.durations(p, arrows, T, q, first)
            else:
                first = .845 if q > 1 else 1.
                ticks = first*q**np.arange(T)
                # All offsets in the second chart are fractions of the optical period.
                legs = []
                for tick in ticks:
                    x = p.copy()
                    x[:, 3] *= tick
                    legs.append(travel.durations(x, arrows, 1, q, tick)[0])
                legs = np.array(legs)
            cap = travel.sum_legs(legs, routes)
            if np.any(cap > budget(age, lengths[-1])+1.e-10):
                raise ValueError('inconsistent travel times')
            caps[f'{label}_{name}'] = cap
    caps['fixed'] = np.maximum.reduce(list(caps.values()))
    caps['retimed_original'], caps['retimed_fractional'] = [budget(age, x) for x in lengths]
    lower = np.minimum(*lengths)
    caps['retimed'] = budget(age, lower)
    caps['shorter'] = budget(age, .8*lower)
    distance = np.linalg.norm(a[rows['origin'], :3]-a[rows['end'], :3], axis=1)
    caps['endpoints'] = age-1+budget(np.ones(len(rows)), distance)
    line = a.copy()
    line[:, :3] = 0.
    line[:, 0] = 1.e-7*np.arange(len(line))
    caps['line'] = travel.sum_legs(travel.durations(line, arrows, T, 1., 1.), routes)
    initial = d.stock[rows['write']-1, rows['origin']]
    # The last measured write can be the stop. Rebuild its closing loads.
    last = d.stock[-1].copy()
    for home, amount in zip(d.mesh.pair.T, [d.gains[-1], -d.gains[-1]], strict=True):
        np.add.at(last, home, amount.astype(int))
    final = np.vstack([d.stock, last])[rows['write'], rows['end']]
    if np.any((initial == 1) & (final != 1)) or np.any(abs(initial-final) == 2):
        raise ValueError('broken load track')
    masks = dict(single=initial == 1, retained=(initial != 1) & (initial == final),
                 lost=(initial != 1) & (initial != final))
    return rows, caps, masks


def envelope(rows, limit):
    """Extrema including interior turning points and either phase orientation."""
    if np.any(limit < 0) or not np.isfinite(limit).all():
        raise ValueError('invalid phase allowance')
    c, a = rows['cross'], rows['offset']
    left, right = cf.plus(rows, -limit), cf.plus(rows, limit)
    turn = np.angle(c)+limit
    hi = np.where(turn % (2*np.pi) <= 2*limit, a+abs(c), np.maximum(left, right))
    lo = np.where((turn+np.pi) % (2*np.pi) <= 2*limit, a-abs(c), np.minimum(left, right))
    return lo, hi


def advantage(rows, theta, limit, slack=1.e-7):
    """Test the entire conditional probability interval with one factor per sign."""
    p = cf.plus(rows, theta*rows['age'])
    lo, hi = envelope(rows, limit)
    if slack < 0:
        raise ValueError('negative slack')
    q = np.clip(p, lo-slack, hi+slack)
    if not ((0 < p) & (p < 1) & (0 < q) & (q < 1)).all():
        raise ArithmeticError('singular reference or projection')
    return np.where(rows['plus'], np.log(p/q), np.log((1-p)/(1-q)))


def budget(age, distance, floor=.998):
    """Total proper time cap with freely retimed appointments."""
    if not 0 <= floor <= 1 or np.any(distance < 0) or np.any(distance >= age):
        raise ValueError('invalid route length or scale floor')
    return age*(1-floor+floor*np.sqrt(1-(distance/age)**2))


def group():
    samples = [sample(k) for k in travel.KEYS]
    rows = np.concatenate([r for r, _, _ in samples])
    caps = {k:np.concatenate([c[k] for _, c, _ in samples]) for k in samples[0][1]}
    masks = {k:np.concatenate([m[k] for _, _, m in samples]) for k in samples[0][2]}
    keys = np.repeat(travel.KEYS, [len(r) for r, _, _ in samples])
    masks.update({k:keys == k for k in travel.KEYS})
    masks.update(all=np.ones(len(rows), bool), origin_zero=rows['origin'] == 0,
                 stayed=rows['stay'], early=rows['write'] <= 24, later=rows['write'] > 24)
    return rows, caps, masks


def calibration():
    """A full L1 write at rest, with unknown frequency on the first turn."""
    book = json.loads((HERE/'manifest.json').read_bytes())
    rows = np.concatenate([cf.observations(f'L1-{seed}', book)
                           for level, seed in cf.BOOKINGS if level == 1])
    logp, upper = cf.curve(rows, cf.GRID)
    if abs(logp.argmax()*cf.DT-RATE) > 1.e-12:
        raise ValueError('changed L1 calibration')
    mix = np.logaddexp.reduce(logp)-np.log(cf.GRID)
    # Duplicate the cell centred on zero at the other end of the circle.
    c = cf.DT*np.arange(cf.GRID+1)
    return c, mix-np.r_[upper, upper[0]]-1.e-7


def common(rows, cap, first, scale=1.):
    """Cover [0,2pi] by frequency bands, clipping end cells at the seam."""
    center, lower = first
    low = np.maximum(0., center-cf.DT/2)
    high = np.minimum(2*np.pi, center+cf.DT/2)
    best, where = np.inf, None
    for i in range(100):
        a, b = i/100, (i+1)/100
        cost = lower[(low <= b+1.e-12) & (high >= a-1.e-12)].min()
        score = advantage(rows, RATE, (b*scale)*cap).sum()
        if cost+score < best:
            best = cost+score
            where = [a, b]
    # At high rates use the L1 test alone.
    late = lower[high >= 1.-1.e-12].min()
    return dict(bound=float(min(best, late)), band=where if best <= late else [1., 2*np.pi], tail=float(late))


def compare(rows, caps, masks):
    scores = {}
    for rate in [RATE, .60, .80]:
        scores[str(rate)] = {}
        for name, cap in caps.items():
            gains = advantage(rows, RATE, rate*cap)
            scores[str(rate)][name] = {k:float(gains[idx].sum()) for k, idx in masks.items()}
    first = calibration()
    joint = {name:common(rows, caps[name], first) for name in ('fixed', 'retimed', 'endpoints')}
    keep = masks['retained']
    joint['retained'] = common(rows[keep], caps['retimed'][keep], first)
    for x in (1.05, 1.10):
        joint[str(x)] = common(rows, caps['retimed'], first, x)
    extra = advantage(rows, RATE, RATE*caps['retimed'], slack=.02)
    return dict(counts={k:int(i.sum()) for k, i in masks.items()}, bounded=scores,
                common=joint, two_percent=float(extra.sum()))


if __name__ == '__main__':
    print(json.dumps(compare(*group()), indent=2, allow_nan=False))
