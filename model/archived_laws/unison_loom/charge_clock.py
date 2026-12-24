"""What does the hand transported with a surviving Loom charge measure? See CHARGE_CLOCK.md."""
import json

import numpy as np

from . import clock_fit as cf, launch_interval, load_signal
from .latency import packet
from .law import HERE, BOOKINGS

ALPHA = .05/50
EXTRA = [('charge', int), ('survived', bool), ('lone', bool), ('hops', int)]


def routes(visits, stop):
    """Trace the hands through the recorded swaps, including those after a pair loss."""
    widths = min(stop, visits.T)
    pos = np.arange(visits.n)
    origins = np.tile(pos, (widths, 1))
    hops = np.zeros_like(origins)
    for h, (u, v, x, _, _) in enumerate(visits.raw[:widths*visits.M]):
        t, k = divmod(h, visits.M)
        if u != x and (u+v) % 2:
            i, j = visits.pair[k]
            origins[t, [i, j]] = origins[t, [j, i]]
            hops[t, [i, j]] = hops[t, [j, i]]+1
    return origins, hops


def classify(d, visits, initial):
    end = np.asarray(visits.ends)-1
    opening = np.vstack([np.asarray(initial)-1, end[:-1]])
    label, start, stop = d['write']-1, d['origin'], d['end']
    origins, hops = routes(visits, int(max(d['write'])))
    if not np.array_equal(start, origins[label, stop]):
        raise ValueError('inconsistent hand transport')
    out = np.empty(len(d), dtype=d.dtype.descr+EXTRA)
    for name in d.dtype.names:
        out[name] = d[name]
    q = out['charge'] = opening[label, start]
    final = end[label, stop]
    out['hops'] = hops[label, stop]
    out['survived'] = (q != 0) & (q == final)
    sign = -np.sign(opening[0].sum())
    out['lone'] = (sign != 0) & (q == sign) & ((opening == sign).sum(1)[label] == 1)
    if (np.any((final != q) & (final != 0))
            or np.any((out['hops'] == 0) != d['stay'])
            or np.any(out['survived'] & d['stay'])):
        raise ValueError('broken charge path')
    return out


def read(key, stop=24):
    info, tape, signs, j, o, c, *_ = packet(key)
    field = launch_interval.instrument(info, tape['lo'][0]-tape['hi'][0],
                                       j[0], c[0], o[1], tape['rate'][1])
    book = json.loads((HERE/'manifest.json').read_bytes())
    d = cf.observations(key, book, stop=stop)
    return classify(d, load_signal.Visits(key), info['initial_loads']), field


def arcs(mask):
    """Project retained cells to intervals on one turn. Split the cell at zero."""
    scale = 2*np.pi/len(mask)
    ix = np.flatnonzero(np.r_[mask, mask[0]])
    if not len(ix):
        return []
    return [[max(0., float((g[0]-.5)*scale)), min(2*np.pi, float((g[-1]+.5)*scale))]
            for g in np.split(ix, np.flatnonzero(np.diff(ix) > 1)+1)]


def derivatives(data, grid):
    """Log likelihood and cell bounds at each phase for a set of like paths."""
    base = np.where(data['plus'], data['offset'], 1-data['offset'])
    a = np.where(data['plus'], data['cross'], -data['cross'])
    table = np.empty((4, grid))
    for k in range(0, grid, 64):
        turn = np.exp(-2j*np.pi*np.arange(k, min(k+64, grid))/grid)
        s = np.outer(turn, a)
        p = base+s.real
        if np.any((p <= 0) | (p >= 1)):
            raise ValueError('boundary sign probability')
        # A tangent to log at a larger argument still bounds it from above.
        # Avoid exploding slopes at rare signs near a node.
        tangent = np.maximum(.001, p)
        table[:, k:k+64] = (np.log(p).sum(1), (np.log(tangent)+p/tangent-1).sum(1),
                            (s.imag/tangent).sum(1), (abs(a)/tangent).sum(1))
    return table


def tiles(data, counts, grid=512):
    """Columns are moving-write angles, rows are increments per extra event."""
    if len(data) != len(counts) or not len(data) or np.any(counts < 0):
        raise ValueError('need one nonnegative count per sign')
    ix = np.arange(grid)
    tables = [(k, derivatives(data[counts == k], grid)) for k in np.unique(counts)]
    half = np.pi/grid
    for start in range(0, grid, 64):
        rows = ix[start:start+64, None]
        ll = limit = dm = de = remainder = 0.
        for k, table in tables:
            value, intercept, slope, scale = table[:, (ix+k*rows) % grid]
            limit = limit+intercept
            ll = ll+value
            dm = dm+slope
            de = de+k*slope
            remainder = remainder+.5*(half*(1+k))**2*scale
        upper = limit+half*(abs(dm)+abs(de))+remainder+1e-8
        yield start, ll, upper


def compare(data, ref, *, extra='quiet', grid=512):
    """Two rates. Use all survivors for quiet time or fresh survivors for extra crossings."""
    if not np.all(data['survived']):
        raise ValueError('need a continuous charge path')
    if extra == 'quiet':
        counts = data['age']-1
    elif extra == 'hops' and np.all(data['age'] == 1):
        counts = data['hops']-1
    else:
        raise ValueError('use fresh hands to test extra crossings')
    baseline = cf.score(data, ref)
    idx = np.arange(grid)
    likelihood = np.empty((grid, grid))
    keep = np.empty_like(likelihood, dtype=bool)
    moves = pauses = equal = -np.inf
    for start, ll, upper in tiles(data, counts, grid):
        rows = idx[start:start+len(ll)]
        likelihood[rows] = ll
        keep[rows] = upper >= baseline+np.log(ALPHA)
        moves = max(moves, upper[:, 0].max())
        if start == 0:
            pauses = upper[0].max()
        equal = max(equal, upper[idx[:len(rows)], rows].max())
    r, c = np.unravel_index(likelihood.argmax(), likelihood.shape)
    return dict(n=len(data), extended=int((counts > 0).sum()), maximum=int(max(counts)),
                best=[float(i*2*np.pi/grid) for i in [c, r]],
                moving=arcs(keep.any(axis=0)), extra=arcs(keep.any(axis=1)),
                gain_vs_no_motion=float(baseline-moves), gain_vs_no_extra=float(baseline-pauses),
                gain_vs_equal=float(baseline-equal), fit_gain=float(likelihood.max()-baseline))


def hand(data, ref):
    if not len(data):
        return None
    fit = cf.fit(data, ref, ALPHA)
    return dict(n=len(data), plus=fit['plus'], best=fit['theta'], intervals=fit['outer_radians'],
                rank=fit['min_singular'], gain=fit['reference_gain']['zero'])


def launch(records, ref, depth=8):
    field = launch_interval.pool([f for d, f in records])
    measure = launch_interval.ranges(field, ALPHA, depth=depth)
    d = np.concatenate([a[a['write'] == 1] for a, _ in records])
    live = d[d['survived']]
    result = hand(live, ref)
    ratio = None
    if measure and result and measure['period'][0] > 0:
        lo, hi = measure['period']
        ratio = [[a/hi, b/lo] for a, b in result['intervals']]
    return dict(field=measure, live=result, ratio=ratio, single=hand(d[d['charge'] == 0], ref),
                minus=hand(live[live['charge'] == -1], ref), plus=hand(live[live['charge'] == 1], ref),
                loss=hand(d[(d['charge'] != 0) & ~d['survived']], ref))


def duration(data, ref, grid=512):
    live = data[data['survived']]
    fresh = live[live['age'] == 1]
    return dict(all=len(data), live=hand(live, ref), single=hand(data[data['charge'] == 0], ref),
                minus=hand(live[live['charge'] == -1], ref), plus=hand(live[live['charge'] == 1], ref),
                lone=hand(live[live['lone']], ref), quiet=compare(live, ref, grid=grid),
                hops=compare(fresh, ref, extra='hops', grid=grid))


def run():
    ref = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    small = [read(f'L1-{s}', 1) for l, s in BOOKINGS if l == 1]
    records = {s: read(f'L2-{s}', 60) for l, s in BOOKINGS if l == 2}
    shorter = [v for k, v in records.items() if k != 6093]
    full = list(records.values())
    result = dict(reference=ref, alpha=ALPHA, first=launch(full, ref), shorter=launch(shorter, ref),
                  L1=launch(small, None))
    for name, entries in [('full', full), ('omit', shorter)]:
        d = np.concatenate([a for a, _ in entries])
        for stop in (24, 60):
            result[name+str(stop)] = duration(d[d['write'] <= stop], ref)
    return result


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
