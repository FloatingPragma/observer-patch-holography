"""Test the static redshift of a proposed radius against the hand from that home."""
import json
from itertools import permutations
from math import log, pi

import numpy as np
from scipy.optimize import linear_sum_assignment

from ..chime import sphere
from ..unison_loom import reader
from . import clock, launch, launch_signal
from .clock import HERE, LOW, RHO


def paths(mesh, pack, order=(0, 1, 2, 3)):
    """Map each first triple to the four homes traversed. Reserve home 0."""
    options = []
    for v in pack:
        a, b, c = [set(pair) for pair in mesh.pair[v['edges']]]
        i, = a & b
        j, = b & c
        start, = a-{i}
        end, = c-{j}
        path = [int(h) for h in (start, i, j, end)]
        route = [path[k] for k in order if path[k] != 0]
        if len(set(route)) != len(route):
            raise ValueError('repeated origin')
        options.append(route)
    taken = {}

    def put(index, seen):
        for h in options[index]:
            if h in seen:
                continue
            seen.add(h)
            if h not in taken or put(taken[h], seen):
                taken[h] = index
                return True
        return False

    for k in range(len(pack)):
        if not put(k, set()):
            raise ArithmeticError('incomplete matching')
    return options, np.asarray(sorted(taken, key=taken.get))


def starts(info, stop=24):
    """An exchange triggers a measurement. Earlier silent writes stayed put."""
    m = reader.layout(info)
    ask = launch_signal.mask(info)
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    origins, ages = [], []
    elapsed = np.zeros(m.n, int)
    for k in range(min(info['passes'], stop)):
        elapsed += 1
        owner = np.arange(m.n)
        for edges in m.visits:
            i, j = m.pair[edges].T
            code = words[i, k, m.slot[edges, 0]]
            swap = ((code//27+code//9 % 3) % 2 == 1) & (code//27 != code//3 % 3)
            owner[i[swap]], owner[j[swap]] = owner[j[swap]], owner[i[swap]]
        if np.any((owner != np.arange(m.n)) & ~ask[k]):
            raise ArithmeticError('unobserved crossing')
        origins.extend(owner[ask[k]])
        ages.extend(elapsed[owner[ask[k]]])
        elapsed[ask[k]] = 0
    return np.asarray(origins), np.asarray(ages)


def chance(d, theta):
    """One low angle per path of a reset hand. Also return its derivative."""
    a = d['age']
    theta = np.broadcast_to(theta, a.shape)
    k = np.arange(d['poly'].shape[1])
    terms = d['poly']*np.exp(-1j*theta[:, None]*k)
    high = d['high']*np.exp(-1j*theta*RHO*a)
    amp = terms.sum(axis=1)+high
    deriv = -1j*((terms*k).sum(axis=1)+RHO*a*high)
    p = abs(amp)**2
    slope = 2*(amp.conj()*deriv).real
    return np.where(d['plus'], p, 1-p), np.where(d['plus'], slope, -slope)


def logloss(d, theta):
    with np.errstate(divide='ignore'):
        return np.log(chance(d, LOW)[0])-np.log(chance(d, theta)[0])


def profile(d, height, vary_angle, depth=11):
    """Cover a common central rate, or a common radial fraction at fixed rate."""
    def rates(x):
        if vary_angle:
            return x*height
        return LOW*np.sqrt((1-x*x)+x*x*height**2)
    ref = np.log(chance(d, LOW)[0]).sum()
    stack = [(0., pi if vary_angle else 1., 0)]
    keep, discarded = [], []
    while stack:
        lo, hi, level = stack.pop()
        if not vary_angle and keep:
            # Upper endpoint only. The nominal prediction at zero always fits.
            break
        mid = rates((lo+hi)/2)
        p, dp = chance(d, mid)
        a, b = rates(lo)-mid, rates(hi)-mid
        r = np.maximum(abs(a), abs(b))*RHO*d['age']/2
        upper = np.minimum(1., p+np.maximum(dp*a, dp*b)+2*r*r+1.e-10)
        lower_loss = float(ref-np.log(upper).sum())
        if lower_loss > log(20)+1.e-6:
            discarded.append(lower_loss)
        elif level == depth:
            keep.append((lo, hi))
        else:
            centre = (lo+hi)/2
            stack.extend([(lo, centre, level+1), (centre, hi, level+1)])
    return dict(range=[float(min(x for x, _ in keep)) if vary_angle else 0.,
                       float(max(y for _, y in keep))] if keep else None,
                lower_bound=min(discarded) if discarded else None)


def sample(info, tape, signs, pack):
    m = reader.layout(info)
    options, homes = paths(m, pack)
    height = abs(np.array([v['x'][0] for v in pack]))
    contrast = (tape['lo']-tape['hi'])[:clock.STOP]
    d = clock.design(info, contrast, signs[:clock.STOP])
    d = d[d['write'] <= 24]
    origin, ages = starts(info)
    if not np.array_equal(ages, d['age']):
        raise ArithmeticError('unknown age')
    index = np.full(m.n, -1)
    index[homes] = np.arange(len(homes))
    use = index[origin] >= 0
    f = height[index[origin[use]]]
    selected = d[use]
    costs = np.full((len(pack), m.n), np.inf)
    for k, choices in enumerate(options):
        for h in choices:
            costs[k, h] = logloss(d[origin == h], LOW*height[k]).sum()
    rows, cols = linear_sum_assignment(costs)
    baseline = logloss(selected, LOW*f).sum()
    if abs(baseline-costs[np.arange(len(pack)), homes].sum()) > 1.e-8:
        raise ArithmeticError('loss assigned to wrong path')
    note = dict(corners=[v['corner'] for v in pack], homes=homes.tolist(), height=height.tolist(),
                exposed=int(len(set(origin[use]))), centre=int(sum(origin == 0)), count=len(f),
                gain=float(baseline), stopped=float(logloss(selected, 0.).sum()),
                minimum=float(costs[rows, cols].sum()), best_homes=cols.tolist())
    return d, origin, m, pack, height, note


def policies(data, order):
    parts, heights = [], []
    for d, origin, m, pack, height, _ in data.values():
        homes = paths(m, pack, order)[1]
        index = np.full(m.n, -1)
        index[homes] = np.arange(len(homes))
        use = index[origin] >= 0
        heights.append(height[index[origin[use]]])
        parts.append(d[use])
    d, h = np.concatenate(parts), np.concatenate(heights)
    return dict(count=len(d), gain=float(logloss(d, LOW*h).sum()),
                angle=profile(d, h, True), fraction=profile(d, h, False))


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    data = {k: sample(*launch.sample(k, row)) for k, row in book.items()}
    notes = [v[-1] for v in data.values()]
    checks = {''.join(map(str, p)): policies(data, p) for p in permutations(range(4))}
    return dict(histories=dict(zip(data, notes, strict=True)),
                totals={j: sum(v[j] for v in notes)
                        for j in ('count', 'exposed', 'centre', 'gain', 'stopped', 'minimum')},
                priorities=checks)


if __name__ == '__main__':
    result = report()
    (HERE/'launch_radius.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['totals'], result['priorities']['0123'])
