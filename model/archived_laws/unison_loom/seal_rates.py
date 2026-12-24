"""Compare waiting and delivery rates using the local Loom seal reader."""
import json
from math import comb

import numpy as np

from . import clock_fit as cf, seal_clock
from .gap_clock import HASH

FIELDS = [('home', int), ('start', int), ('tail', int), ('delivery', int),
          ('charge', int), ('offset', float), ('cross', complex), ('plus', bool)]


def record(key):
    """Keep the charge and two intervals alongside each terminal sign."""
    info, diff, reset, delay, bits = seal_clock.delivered(key)
    age, offset, cross = seal_clock.design(info, diff, reset)
    result = np.empty(len(age), dtype=FIELDS)
    result['home'] = np.arange(len(age))
    result['start'], result['tail'] = info['passes']-age, age
    result['delivery'], result['plus'] = delay, bits > 0
    result['charge'] = np.array(info['final_loads'])-1
    result['offset'], result['cross'] = offset, cross
    return result


def logp(rows, theta, beta):
    p = cf.plus(rows, theta*rows['tail']+beta*rows['delivery'])
    if np.any((p < -1.e-12) | (p > 1+1.e-12)):
        raise ArithmeticError('invalid sign prediction')
    p = np.clip(p, 0., 1.)
    with np.errstate(divide='ignore'):
        return np.log(np.where(rows['plus'], p, 1-p))


def box_score(rows, x, y, w, h):
    """Upper bound log likelihood throughout each closed rectangle."""
    return phase_bound(rows, rows['tail'], rows['delivery'], x, y, w, h)


def phase_bound(rows, a, d, x, y, w, h):
    """Bound a common linear phase with either sign of each coefficient."""
    z = np.where(rows['plus'], rows['cross'], -rows['cross'])
    base = np.where(rows['plus'], rows['offset'], 1-rows['offset'])+1.e-9
    amp = abs(z)
    bend = .5*amp*(abs(a)*w+abs(d)*h)**2
    ceiling = base+amp
    out = []
    for k in range(0, len(x), 64):
        sl = slice(k, k+64)
        q = z*np.exp(-1j*(x[sl, None]*a+y[sl, None]*d))
        middle = base+q.real+bend
        if np.any(middle <= 0):
            raise ArithmeticError('singular tangent')
        value = np.log(np.minimum(middle, ceiling)).sum(axis=1)
        slope = np.where(middle >= ceiling, 0., q.imag/middle)
        out.append(value+w*abs(slope@a)+h*abs(slope@d))
    return np.concatenate(out)


def intervals(index, step):
    v = np.unique(index)
    return [[float(t[0]*step), float((t[-1]+1)*step)]
            for t in np.split(v, np.flatnonzero(np.diff(v) > 1)+1) if len(t)]


def cover(rows, reference, depth=14, alpha=.05):
    """Project a simultaneous confidence region for two turns onto each axis."""
    if not len(rows) or not 0 < alpha < 1 or not 1 <= depth <= 24:
        raise ValueError('need data, a valid size and a bounded search depth')
    reference_log = float(logp(rows, reference, reference).sum())
    if not np.isfinite(reference_log):
        raise ArithmeticError('need a positive reference likelihood')
    threshold = reference_log+np.log(alpha)-1.e-7
    i, j = np.array([0]), np.array([0])
    for layer in range(depth+1):
        radius = np.pi/2**layer
        gain = box_score(rows, (2*i+1)*radius, (2*j+1)*radius, radius, radius)
        keep = gain >= threshold
        if not keep.any():
            raise ArithmeticError('missing reference')
        i, j = i[keep], j[keep]
        if layer < depth:
            i = 2*np.repeat(i, 4)+np.tile([0, 0, 1, 1], len(i))
            j = 2*np.repeat(j, 4)+np.tile([0, 1, 0, 1], len(j))
    step = 2*radius
    return dict(reference=reference_log, counts=len(rows), size=len(i),
                active=intervals(i, step), delivery=intervals(j, step),
                difference=[float((i-j-1).min()*step), float((i-j+1).max()*step)],
                ratio=[float(np.min(i/(j+1))), float(np.max((i+1)/j)) if j.min() else None])


def seal_test(rows, reference, allowance):
    """Test a stationary hand frozen after repair, allowing detector error."""
    if np.any(rows['tail']) or not 0 < allowance <= 1:
        raise ValueError('need a reset at stop and valid allowance')
    f = cf.plus(rows, 0.)
    p = cf.plus(rows, reference*rows['delivery'])
    if not ((0 < p) & (p < 1)).all():
        raise ArithmeticError('need a nonsingular forecast')
    q = np.clip(p, f-allowance, f+allowance)
    hit = rows['plus']
    return float(np.log(np.where(hit, p, 1-p)/np.where(hit, q, 1-q)).sum())


def witnesses(rows):
    """Two independent analysers at each corner of an L-shaped set of exposures."""
    pairs = {}
    for a, d in np.unique(rows[['tail', 'delivery']]):
        group = rows[(rows['tail'] == a) & (rows['delivery'] == d)]
        c = group['cross']
        det = (c[:, None].conj()*c[None, :]).imag
        i, j = np.unravel_index(det.argmax(), det.shape)
        if det[i, j] > .0001:
            pairs[int(a), int(d)] = [int(group['home'][i]), int(group['home'][j]), float(det[i, j])]
    options = [[(a, d), (a+1, d), (a, d+1)] for a, d in pairs
               if (a+1, d) in pairs and (a, d+1) in pairs]
    if not options:
        return []
    chosen = max(options, key=lambda group:min(pairs[v][2] for v in group))
    return [[*v, *pairs[v]] for v in chosen]


def charged_test(rows, reference, cells=32768):
    """Rates admitted by the charged seals alone, without any active phase estimate."""
    if np.any(rows['charge'] == 0) or np.any(rows['tail']):
        raise ValueError('need charged resets at the last active write')
    step = 2*np.pi/cells
    test = float(logp(rows, reference, reference).sum())
    mid = step*(np.arange(cells)+.5)
    high = box_score(rows, mid*0, mid, 0., step/2)
    bands = intervals(np.flatnonzero(high >= test-np.log(20)-1.e-7), step)
    # A wider interval than the low-rate solution in the single loads.
    alias = (mid+step/2 >= .247) & (mid-step/2 <= .256)
    witness = test-logp(rows, reference, .247).sum()
    return dict(outer=bands, alias_gain=float(test-high[alias].max()-1.e-7),
                alias_witness=float(witness),
                best_gain=float(high.max()-test+1.e-7))


def matched_shift(books):
    """Condition on each booking, basis, delivery count and number of minus signs."""
    law = {0:1}
    score, informative = 0, []
    for key, rows in books.items():
        fresh = rows[rows['tail'] == 0]
        for d in np.unique(fresh['delivery']):
            for odd in (0, 1):
                group = fresh[(fresh['delivery'] == d) & (fresh['home'] % 2 == odd)]
                n = len(group)
                charged = group['charge'] != 0
                k, f = int(charged.sum()), int((~group['plus']).sum())
                if k in (0, n) or f in (0, n):
                    continue
                if d != 22:
                    raise ValueError('unexpected informative setting')
                h = int((charged & ~group['plus']).sum())
                informative.append([key, odd, n, k, f, h])
                # At 22*pi/6 a small phase reduction increases minus
                # probability on the even analyser and decreases it on the odd.
                sign = 1-2*odd
                score += sign*h
                out = {}
                for j in range(max(0, f+k-n), min(k, f)+1):
                    ways = comb(k, j)*comb(n-k, f-j)
                    for z, count in law.items():
                        v = z+sign*j
                        out[v] = out.get(v, 0)+count*ways
                law = out
    total = sum(law.values())
    right = sum(v for z,v in law.items() if z >= score)
    left = sum(v for z,v in law.items() if z <= score)
    return dict(informative=informative, score=score, allocations=total,
                upper=right/total, lower=left/total, two_sided=min(1., 2*min(left, right)/total))


def panel(rows, reference):
    result = {}
    for kind, keep in [('single', rows['charge'] == 0), ('charged', rows['charge'] != 0),
                       ('both', np.ones(len(rows), bool))]:
        sample = rows[keep & (rows['tail'] == 0)]
        p = cf.plus(sample, reference*sample['delivery'])
        result[kind] = dict(n=len(sample), plus=int(sample['plus'].sum()), expected=float(p.sum()),
                            log_gain=seal_test(sample, reference, .05))
    return result


def run():
    from .travel import RATE

    data = {k:record(k) for k in seal_clock.KEYS}
    smaller, rows = [np.concatenate([x for k,x in data.items() if k.startswith(level)])
                     for level in ['L1-', 'L2-']]
    single = rows[rows['charge'] == 0]
    charged = rows[rows['charge'] != 0]
    return dict(manifest=HASH, reference=RATE, small=panel(smaller, RATE),
                resets=panel(rows, RATE), all_seals=cover(rows, RATE),
                single=cover(single, RATE), charged=charged_test(charged, RATE),
                matched=matched_shift({k:x for k,x in data.items() if k.startswith('L2-')}),
                witnesses={k:witnesses(x[x['charge'] == 0]) for k,x in data.items()})


if __name__ == '__main__':
    print(json.dumps(run(), indent=2, allow_nan=False))
