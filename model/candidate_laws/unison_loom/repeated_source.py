"""Test the signed kinetic contrast on subsequent releases of the same clock."""
import json

import numpy as np

from . import polarity_clock as pc, polarity_region, product_replay, return_clock, seal_rates, travel
from .law import HERE

END = return_clock.STOP


def collect(key, limit=END, *, same_loops=True):
    """Condition separately at each launch. Compare to the electric meters."""
    if not 3 <= limit <= END:
        raise ValueError('outside the calibrated prefix')
    R = polarity_region.Region(key)
    src, (o, c, _) = product_replay.record(key, limit)
    t = len(src.gain)
    electric = product_replay.predict(src, 0.)[1]
    check = product_replay.predict(src, 0., other=True)[1]
    if np.max(abs(check-electric)) > 1.e-5 or not np.array_equal(src.gain,R.d.gains[:t]):
        raise ValueError('inconsistent reference field')
    # Place S on the following local increment. The first two stay unshifted.
    n = R.d.mesh.n
    source = np.zeros((t,n))
    admitted = np.zeros((t,n), bool)
    ambiguous = np.zeros((t,n), bool)
    stats = np.zeros((t,2,3))
    for k in range(1, t-1):
        R.select(k+1)
        y = electric[k]-src.gain[k]
        error = (o[k+1]+c[k])/2-electric[k]
        W = np.zeros((2,len(y)))
        for h in range(n):
            if not R.admission(h):
                continue
            admitted[k+1,h] = True
            count, s, pure, v = pc.contrast(R,h,y,same_loops=same_loops)
            if count == 1:
                continue
            source[k+1,h] = s
            ambiguous[k+1,h] = True
            z = np.array([s, s-pure])
            W += z[:,None]*v
            stats[k+1,:,0] += z*z
        stats[k+1,:,1] = stats[k+1,:,0]+W@error
        stats[k+1,:,2] = 1.5*np.sum(W*W,axis=1)
    return dict(source=source, admitted=admitted, ambiguous=ambiguous, stats=stats)


FIELDS = [('origin', int), ('start', int), ('end', int), ('age', int), ('plus', bool),
          ('offset', float), ('cross', complex), ('seal', bool), ('terms', int), ('shift', float)]


def spans(key, source, ambiguous):
    """Count each central increment once. Cap active sign calibration, not silent tails."""
    t, n = source.shape
    if (t > END or source.shape != ambiguous.shape or ambiguous.dtype != bool
            or np.any(source[~ambiguous])
            or not np.isfinite(source).all()):
        raise ValueError('invalid source panel')
    d, _, _, _, _, data = travel.prep(key)
    if t > len(d.stock) or n != d.mesh.n:
        raise ValueError('source outside the booking')
    active = data[data['write'] <= t]
    out = []
    used = np.zeros_like(ambiguous, dtype=int)
    for row in active:
        h, stop, age = row['origin'], row['write'], row['age']
        start = stop-age
        used[start:stop,h] += 1
        hits = int(ambiguous[start:stop,h].sum())
        out.append((h, start, stop, age, row['plus'], row['offset'], row['cross'],
                    False, hits, source[start:stop,h].sum()))
    for row in seal_rates.record(key):
        h, start = row['home'], row['start']
        used[start:,h] += 1
        hits = int(ambiguous[start:,h].sum())
        age = row['tail']+row['delivery']
        out.append((h, start, start+age, age, row['plus'], row['offset'], row['cross'],
                    True, hits, source[start:,h].sum()))
    if np.any(used>1) or (len(d.stock) == t and not np.all(used)):
        raise ValueError('inconsistent clock coverage')
    # A sign later than the checked window may contain multiple early terms.
    # Bound its total even if its analyser is unavailable.
    unseen = np.where(used, 0., source).sum(axis=0)
    return np.array(out, FIELDS), int(ambiguous[used==0].sum()), unseen


def cover(rows, *, limit=5., risk=.01, depth=8):
    """Project a simultaneous confidence set for the active turn and signed response."""
    if not len(rows) or not 0 < risk < 1 or limit <= 0 or depth < 1:
        raise ValueError('invalid comparison')
    a = rows['age']
    d = -rows['shift']
    p = pc.clock.plus(rows, a*np.pi/6)
    ref = np.log(np.where(rows['plus'], p, 1-p)).sum()
    cutoff = ref+np.log(risk)-1.e-7
    i, j = np.array([0]), np.array([0])
    w, h = np.pi, limit
    # Subdivide the turn first when a write changes the phase much
    # more than the tested source. Keep integer cell numbers for unions.
    for step in range(depth+7):
        w /= 2
        i = 2*np.repeat(i, 2)+np.tile([0,1], len(i))
        j = np.repeat(j, 2)
        if step >= 7:
            h /= 2
            j = 2*np.repeat(j, 2)+np.tile([0,1], len(j))
            i = np.repeat(i, 2)
        high = seal_rates.phase_bound(rows, a, d, (2*i+1)*w, (2*j+1)*h-limit, w, h)
        i, j = i[high >= cutoff], j[high >= cutoff]
        if not len(i):
            raise ArithmeticError('lost the reference')
    return dict(turn=seal_rates.intervals(i, 2*w),
                response=[[lo-limit,hi-limit] for lo,hi in seal_rates.intervals(j, 2*h)])


def compare(rows, late):
    """These forecasts use the level 1 calibration, with no refit here."""
    theta = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    subset = rows[rows['terms'] > 0]
    cases = {}
    for value in (1, -1, .1):
        m = pc.test_shift(subset, theta, value*subset['shift'])
        # Use the measured affinity on this prefix and pure-hand overlap
        # on each unavailable tail. This never requires its long link replay.
        affinity = 2*(1-m['lower'])*np.prod(abs(np.cos(value*late/2)))
        m['with_late'] = float((1+np.sqrt(max(0., 1-affinity**2)))/2)
        cases[str(value)] = m
    return dict(count=len(rows), exposed=len(subset), terms=int(subset['terms'].sum()),
                max_terms=int(subset['terms'].max()), cases=cases, region=cover(rows))


def summarize(prepared):
    parts, misses, late, meters = [], 0, [], []
    counts = {}
    for key, data in prepared.items():
        x, missed, unknown = spans(key, data['source'], data['ambiguous'])
        counts[key] = dict(admitted=int(data['admitted'].sum()),
                           ambiguous=int(data['ambiguous'].sum()), late=missed)
        parts.append(x)
        late.append(unknown)
        misses += missed
        meters.append(data['stats'].sum(axis=0))
    all_rows = np.concatenate(parts)
    if int(all_rows['terms'].sum())+misses != sum(c['ambiguous'] for c in counts.values()):
        raise ArithmeticError('missing or duplicated source')
    electric = {}
    for label,(xx,xy,v) in zip(['full','cross'], sum(meters), strict=True):
        electric[label] = dict(multiplier=float(xy/xx), se=float(np.sqrt(v)/xx), power=float(xx))
    active = all_rows[~all_rows['seal']]
    # When scoring only active signs, include the unscored seal exposures
    # as unknown analysers too in the optional all-readings bound.
    seals = all_rows[all_rows['seal']]
    return dict(counts=counts, electric=electric,
                active=compare(active, np.concatenate([*late, seals['shift']])),
                pooled=compare(all_rows, np.concatenate(late)))


def run():
    return {name:summarize({key:collect(key, same_loops=hold) for key in travel.KEYS})
            for name,hold in [('fixed_loops',True), ('all_transfers',False)]}


if __name__ == '__main__':
    print(json.dumps(run(), indent=2, allow_nan=False))
