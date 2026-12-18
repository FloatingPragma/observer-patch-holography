"""What would a moving Loom hand read on the three appointment charts?"""
from hashlib import sha256
import json

import numpy as np

from . import clock_fit as cf, cutoff_events as ev
from .gap_clock import HASH
from .law import HERE

CHARTS = dict(steady=(1., 1.), growing=(1., .999), shrinking=(.84, 1.001))


def chart(key):
    d = ev.read(key)
    opposite = np.array(json.loads((HERE/'cutoff_dimension.json').read_bytes())['certificate']['opposite'])
    p = np.array(json.loads((HERE/'cutoff_events.json').read_bytes())[key]['sites'], np.int64)
    ev.certify(d, opposite, p)
    i, j, wrap = ev.edges(d)['hands'].T
    r2 = np.sum((p[i, :3]-p[j, :3])**2, axis=1)
    return d, p[i, 3], p[j, 3], wrap, r2, p[:ev.N, :3]/ev.UNIT


def durations(start, end, radius2, period, q):
    """Timelike geodesic and comoving durations in units of one home period."""
    dt = end-start
    square = dt**2-radius2
    if np.any((dt <= 0) | (square <= 0)) or np.any((start < 0) | (end > period)):
        raise ValueError('need timelike legs inside one period')
    if q == 1:
        return np.sqrt(square)/period, dt/period
    h = -np.log(q)
    u, v = period-(1-q)*start, period-(1-q)*end
    tau = 2*np.arcsinh((1-q)*np.sqrt(square/(u*v))/2)/h
    return tau, -np.log1p(-(1-q)*dt/u)/h


def legs(data, b, q, stop, line=False):
    d, start, end, wrap, radius2, _ = data
    period = b*q**np.arange(stop)[:, None]
    if line:
        i, j, _ = ev.edges(d)['hands'].T
        radius2 = ((i-j)*.1)**2
    s, e = start/ev.UNIT, end/ev.UNIT+period*wrap
    tau, home = durations(s, e, radius2/ev.UNIT**2, period, q)
    return np.stack([tau, home], axis=-1).reshape(stop, 4, d.mesh.n, 2)


def carry(d, rows, intervals):
    """Add the incoming leg, exchange the elapsed readings, then finish the route."""
    mesh = d.mesh
    n = mesh.n
    elapsed = np.zeros((n, intervals.shape[-1]))
    age = np.zeros(n, int)
    if not ((rows['write'] >= 1) & (rows['write'] <= len(intervals))).all():
        raise ValueError('sign outside interval history')
    out = np.empty((len(rows), intervals.shape[-1]))
    for t, leg in enumerate(intervals):
        here = np.arange(n)
        age += 1
        stock = d.stock[t].copy()
        touched = np.zeros(n, bool)
        for group in mesh.visits:
            pair = mesh.pair[group]
            elapsed[pair] += leg[mesh.slot[group], pair]
            a, b = pair.T
            f = d.gains[t, group].astype(int)
            odd = (stock[a]+stock[b]) % 2
            stock[a] += f
            stock[b] -= f
            touched[pair[f != 0]] = True
            i, j = pair[(f != 0) & (odd == 1)].T
            elapsed[i], elapsed[j] = elapsed[j], elapsed[i]
            here[i], here[j] = here[j], here[i]
        elapsed += leg[3]
        mask = rows['write'] == t+1
        r = rows[mask]
        end = np.flatnonzero(touched)
        if not (np.array_equal(r['end'], end) and np.array_equal(r['origin'], here[end])
                and np.array_equal(r['age'], age[here[end]])
                and np.array_equal(stock, d.stock[t+1])):
            raise ValueError('inconsistent triggers, loads or transported origins')
        out[mask] = elapsed[end]
        elapsed[end] = 0.
        age[end] = 0
    return out


def sample():
    manifest = (HERE/'manifest.json').read_bytes()
    if sha256(manifest).hexdigest() != HASH:
        raise ValueError('unknown source')
    book = json.loads(manifest)
    prior = json.loads((HERE/'clock_fit.json').read_bytes())
    theta = prior['calibration']['theta']
    blocks = []
    for key in ev.KEYS:
        data = chart(key)
        d, start, end, wrap, radius2, homes = data
        rows = cf.observations(key, book, stop=prior['window'])
        t = prior['window']
        clocks = [legs(data, b, q, t) for b, q in CHARTS.values()]
        clocks.append(legs(data, 1., 1., t, line=True))
        distance = np.sqrt(radius2).reshape(1, 4, d.mesh.n, 1)/ev.UNIT
        clocks.append(np.broadcast_to(distance, (t, *distance.shape[1:])))
        values = carry(d, rows, np.concatenate(clocks, axis=-1))
        readings = values[:, :-1]
        chord = np.linalg.norm(homes[rows['origin']]-homes[rows['end']], axis=1)
        lengths = np.column_stack([values[:, -1], chord])
        if not np.allclose(readings[:, 1::2], rows['age'][:, None], rtol=0, atol=1e-12):
            raise ValueError('comoving durations do not telescope')
        stock = d.stock[rows['write']-1, rows['origin']]
        final = d.stock[rows['write'], rows['end']]
        squared = (wrap*ev.PERIOD+end-start)**2
        k = np.argmax(radius2/squared)
        if np.any(400*radius2 >= 399*squared):
            raise ValueError('insufficient time for common speed')
        blocks.append((key, rows, readings[:, ::2], stock, final, lengths,
                       (int(radius2[k]), int(squared[k]))))
    return theta, blocks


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


def advantage(rows, theta, limit):
    """Test the entire conditional probability interval with one factor per sign."""
    p = cf.plus(rows, theta*rows['age'])
    q = np.clip(p, *envelope(rows, limit))
    if not ((0 < p) & (p < 1) & (0 < q) & (q < 1)).all():
        raise ArithmeticError('singular reference or projection')
    return np.where(rows['plus'], np.log(p/q), np.log((1-p)/(1-q)))


def frequency(rows, theta, elapsed, steps=512):
    """Bound the likelihood at every fixed rate between -4 pi and 4 pi."""
    c = np.where(rows['plus'], rows['cross'], -rows['cross'])
    a = np.where(rows['plus'], rows['offset'], 1-rows['offset'])
    ref = cf.score(rows, theta)
    centers = 4*np.pi*((np.arange(steps)+.5)*2/steps-1)
    radius = 4*np.pi/steps
    best, rate = -np.inf, None
    while True:
        keep = []
        err = .5*abs(c)*(radius*elapsed)**2
        for start in range(0, len(centers), 64):
            block = centers[start:start+64]
            z = c*np.exp(-1j*np.outer(block, elapsed))
            p = a+z.real
            if p.min() <= 0 or p.max() >= 1:
                raise ArithmeticError('ambiguous probability')
            ll = np.log(p).sum(axis=1)
            slope = ((elapsed*z.imag)/p).sum(axis=1)
            upper = ll+radius*abs(slope)+(err/p).sum(axis=1)
            i = ll.argmax()
            if ll[i] > best:
                best, rate = ll[i], block[i]
            keep.append(upper)
        upper = np.concatenate(keep)
        limit = max(best, upper.max())
        if limit-best < .001:
            return dict(rate=float(rate), sampled=float(ref-best), lower=float(ref-limit-1e-8))
        if radius < 1e-9:
            raise ArithmeticError('insufficient precision')
        live = centers[upper >= best-1e-8]
        radius /= 2
        centers = np.r_[live-radius, live+radius]


def budget(age, distance, floor=.998):
    """Total proper time cap with freely retimed appointments."""
    if not 0 <= floor <= 1 or np.any(distance < 0) or np.any(distance >= age):
        raise ValueError('invalid route length or scale floor')
    return age*(1-floor+floor*np.sqrt(1-(distance/age)**2))


def compare(theta, blocks):
    rows, times, stock, final, lengths = [
        np.concatenate(column) for column in list(zip(*blocks, strict=True))[1:6]]
    ratio = max(a/b for *_, (a, b) in blocks)
    age = rows['age']
    route = budget(age, lengths[:, 0])
    endpoint = age-1+budget(np.ones(len(rows)), lengths[:, 1])
    if (times[:, :3] > route[:, None]+1.e-11).any():
        raise ValueError('retiming made a route shorter')
    caps = dict(steady=times[:, 0], growing=times[:, 1], shrinking=times[:, 2],
                retimed=route, shorter=budget(age, .8*lengths[:, 0]),
                endpoints=endpoint, line=times[:, 3])
    panels = dict(all=np.ones(len(rows), bool), single=stock == 1,
                  retained=(stock != 1) & (stock == final),
                  lost=(stock != 1) & (stock != final), no_swap=rows['stay'],
                  home_zero=rows['origin'] == 0)
    keys = np.repeat([k for k, *_ in blocks], [len(r) for _, r, *_ in blocks])
    panels.update({k:keys == k for k in ev.KEYS})
    scores = {}
    for w in [theta, .60, .80]:
        scores[str(w)] = {}
        for name, cap in caps.items():
            gains = advantage(rows, theta, w*cap)
            scores[str(w)][name] = {k:float(gains[idx].sum()) for k, idx in panels.items()}
    direct = {k:frequency(rows, theta, caps[k]) for k in [*CHARTS, 'line']}
    return dict(counts={k:int(i.sum()) for k, i in panels.items()}, direct=direct,
                bounded=scores, speed_squared=ratio, tied_rate=theta/.05)


if __name__ == '__main__':
    print(json.dumps(compare(*sample()), indent=2, allow_nan=False))
