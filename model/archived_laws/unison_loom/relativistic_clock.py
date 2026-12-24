"""Shared contacts and candidate clock conversions on the delivered Loom histories."""
import heapq
import json

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from ..chime import sphere
from ..unison_dwell.read import receive
from . import clock_fit as cf, hand_clock, journal_range, reader
from .law import BOOKINGS, HERE


def contacts(info, tape):
    """Two shared appointments calibrate, later ones check. Also test cycle closure."""
    mesh = reader.layout(info)
    left, right = mesh.pair.T
    x, y = mesh.slot.T
    t = info['passes']
    codes = sphere._codes(info).reshape(mesh.n, t, 3).astype(int)
    a, b = codes[left, :, x], codes[right, :, y]
    if not np.array_equal(27*(a//9 % 3)+9*(a//27)+3*(a % 3)+a//3 % 3, b):
        raise ValueError('different contact')
    clocks = 1+3*np.arange(t)
    lhs, rhs = clocks+x[:, None], clocks+y[:, None]
    beta = rhs[:, 0]-lhs[:, 0]
    residual = rhs[:, 2:]-lhs[:, 2:]-beta[:, None]
    cycles = []
    for corners, paths, backwards in mesh.rings:
        for corner, path, rev in zip(corners, paths, backwards, strict=True):
            offsets = np.where(rev, -beta[path], beta[path])
            homes = np.where(rev, right[path], left[path])
            cycles.append(dict(corner=int(corner), homes=homes.tolist(),
                               offsets=offsets.tolist(), total=int(offsets.sum())))
    failed = [v for v in cycles if v['total']]
    # Counter at the end of the previous write, before each shared appointment.
    # Require different ring addresses and the first three strictly increasing pairs.
    corner = hand_clock.addresses(info['faces'])
    counts = np.zeros((t, mesh.n), int)
    counts[1:] = hand_clock.increments(tape['rate'][:-1], corner).cumsum(axis=0)
    trials = []
    for i, j in mesh.pair:
        if corner[i] == corner[j]:
            continue
        pair = counts[:, [i, j]]
        selected = [0]
        for k in range(1, t):
            if np.all(pair[k] > pair[selected[-1]]):
                selected.append(k)
                if len(selected) == 3:
                    break
        if len(selected) == 3:
            p, q, r = pair[selected]
            cross = (r[1]-p[1])*(q[0]-p[0]) - (q[1]-p[1])*(r[0]-p[0])
            trials.append(dict(homes=[int(i), int(j)], writes=[k+1 for k in selected],
                               counters=pair[selected].tolist(), cross=int(cross)))
    other = [v for v in trials if v['cross']]
    return dict(pairs=len(beta), later=int(residual.size),
                mismatches=int(np.count_nonzero(residual)), rings=len(cycles),
                nonclosing=len(failed), cycle=next(iter(failed), None),
                different_corners=int(sum(corner[left] != corner[right])),
                three_increases=len(trials), rejects=len(other), example=next(iter(other), None))


def distances(links):
    n = len(links)
    adj = csr_matrix((np.ones(3*n), (np.repeat(np.arange(n), 3), np.ravel(links))),
                     shape=(n, n))
    return shortest_path(adj, directed=False, unweighted=True).astype(int)


def counts(dist, rows):
    # Closed intervals in active commitment ancestry, both tips at the origin.
    if np.any(rows['age'] >= rows['write']):
        raise ValueError('initial header is outside active order')
    values = rows['age'][:, None]+1-2*dist[rows['origin']]
    return np.maximum(values, 0).sum(axis=1)


def paired(info, rows):
    dist = distances(info['neighbors'])
    d = dist[0, rows['origin']]
    out, back = journal_range.ancestry(info['neighbors'], info['passes'])
    if out != [int(x) if x < info['passes'] else None for x in dist[0]]:
        raise ValueError('outward mark')
    if back != [int(2*x) if 2*x < info['passes'] else None for x in dist[0]]:
        raise ValueError('return mark')
    active = rows[rows['write'] > rows['age']]
    mask = ((rows['write']-rows['age'] > d) & (rows['write']+d <= info['passes']))
    selected = rows[mask]
    candidates = selected[(selected['origin'] != 0) & selected['stay']]
    example = None
    if len(candidates):
        r = candidates[np.argmax(dist[0, candidates['origin']])]
        origin = int(r['origin'])
        lag = int(dist[0, origin])
        b = int(r['write'])
        tips = [b-int(r['age']), b]
        example = dict(origin=origin, sign=1 if r['plus'] else -1,
                       matches=[[x-lag, x, x+lag] for x in tips])
    return selected, d[mask], active, counts(dist, active), example


def q(x, hops):
    """x = exp(-one central active-write duration times c/R)."""
    a = np.power(x, hops)
    return (2*a)/(1+a*a)


def make_bound(rows, hops, grid):
    """Upper log likelihood for an entire rectangle in central phase and x."""
    shell = np.unique(hops)
    table = np.stack([cf.curve(rows[hops == d], grid)[1] for d in shell])
    # Repeat the cell centred on zero at 2 pi. Sparse table for maxima on ranges.
    table = np.column_stack((table, table[:, 0]))
    levels = [table]
    span = 1
    while 2*span <= grid+1:
        levels.append(np.maximum(levels[-1], np.roll(levels[-1], -span, axis=1)))
        span *= 2
    levels = np.stack(levels)
    idx = np.arange(len(shell))
    def bound(low, high, x0, x1):
        # low, high in turns. Include both cells on a boundary.
        i = np.maximum(0, np.ceil(grid*low*q(x0, shell)-.5000001).astype(int))
        j = np.minimum(grid, np.floor(grid*high*q(x1, shell)+.5000001).astype(int))
        level = np.floor(np.log2(j-i+1)).astype(int)
        stop = j+1-(1 << level)
        return float(np.maximum(levels[level, idx, i], levels[level, idx, stop]).sum())
    return bound


def profile(rows, hops, reference, depth=12, grid=cf.GRID):
    """Project a conditional 95% outer set on the radius parameter."""
    frozen = cf.score(rows, reference)
    cutoff = frozen+np.log(.05)-1e-8
    bound = make_bound(rows, hops, grid)
    # Visit boxes from the smallest possible x. Stop at the first
    # surviving leaf. It bounds the entire projection from below.
    boxes = [(0., 0, 1., 0., 1.)]
    x = None
    while boxes:
        w, neg_depth, z, u, v = heapq.heappop(boxes)
        if bound(u,v,w,z) < cutoff:
            continue
        if -neg_depth == depth:
            x = w
            break
        for a,b in ((u,(u+v)/2), ((u+v)/2,v)):
            for c,d in ((w,(w+z)/2), ((w+z)/2,z)):
                heapq.heappush(boxes, (c,neg_depth-1,d,a,b))
    # Fixed control, half rate at 13 hops. Optimize central phase against it.
    half = np.exp(-np.arccosh(2)/13)
    best = max(bound(i/grid, (i+1)/grid, half, half) for i in range(grid))
    out = dict(n=len(rows), sites=int(len(np.unique(rows['origin']))),
               largest=int(hops.max()), per_hop=np.bincount(hops).tolist(),
               depth=depth, half_gain_lower=frozen-best)
    if x is not None:
        out.update(x_min=x, lower_at_13=float(q(x, 13)),
                   lower_at_max=float(q(x, int(hops.max()))))
    return out


def diamond(rows, size, reference):
    """Separate free scale for each proposed power of inclusive interval size."""
    plain = cf.score(rows, reference)
    result = dict(n=len(rows))
    for dim in (4, 3):
        # Use the continuous-cell bound with non-integer exposures.
        d = np.empty(len(rows), dtype=[('age', float), ('plus', bool),
                                      ('offset', float), ('cross', complex)])
        for k in ('plus', 'offset', 'cross'):
            d[k] = rows[k]
        d['age'] = (size/2.)**(1/dim)
        # Noninteger exposures have no 2 pi period. Include the right endpoint.
        ll, upper = cf.curve(d, cf.GRID)
        radius = np.pi/cf.GRID
        phase = 2*np.pi*d['age']
        p = cf.plus(d, phase)
        final = np.log(np.where(d['plus'], p, 1-p)+radius*abs(d['cross'])*d['age']).sum()
        result[str(dim)] = dict(gain_lower=plain-float(max(upper.max(), final)),
                                grid_estimate=float(ll.argmax()*cf.DT))
    return result


def run():
    book = json.loads((HERE/'manifest.json').read_bytes())
    train, held, individual = [], {}, {}
    for level, seed in BOOKINGS:
        key = f'L{level}-{seed}'
        info, tape, signs, receipts = receive(HERE/'records'/key)
        if receipts != book[key]['receipts']:
            raise ValueError('different receipt')
        digest = receipts[0]['active_sha256']
        journal_range.active_chain(info, tape, signs, digest)
        rows = cf.observations(key, book)
        item = dict(contacts(info, tape), active_sha256=digest)
        if level == 1:
            train.append(rows)
        else:
            paired_rows, hops, active, size, example = paired(info, rows)
            held[key] = paired_rows, hops, active, size
            item.update(matched=len(hops), stationary=int(sum(paired_rows['stay'])), example_lag=example)
        individual[key] = item
    frozen = cf.fit(np.concatenate(train))['theta']
    omit = max(held, key=lambda k: book[k]['writes'])
    out = dict(frozen=frozen, individual=individual, omit=omit)
    for label, skip in [('all', None), ('shorter', omit)]:
        rows, hops, active, size = [np.concatenate(v) for v in
            zip(*(x for k,x in held.items() if k != skip), strict=True)]
        stay = rows['stay']
        out[label] = dict(echo=profile(rows, hops, frozen),
                          stay=profile(rows[stay], hops[stay], frozen),
                          count=diamond(active, size, frozen))
    return out


if __name__ == '__main__':
    (HERE/'relativistic_clock.json').write_text(json.dumps(run(), indent=2, allow_nan=False)+'\n')
