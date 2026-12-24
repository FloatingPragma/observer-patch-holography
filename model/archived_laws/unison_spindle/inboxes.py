"""Use the two signed deliveries. Compare comoving and stationary home clocks."""
import json
from math import exp, expm1, hypot, log, pi, sqrt

import numpy as np
from scipy.optimize import brentq

from . import paired, radar, spacing
from .clock import HERE
from ..chime import delivery


def budget(h, written, gap):
    """Best comoving reach in period units for equal reciprocal deadlines."""
    if h == 0:
        return float(gap)
    return exp(-written*h)*(-expm1(-gap*h))/h


def ceiling(length, written, gap):
    if length > gap:
        return None
    return float(brentq(lambda h: budget(h, written, gap)-length, 0., 1., xtol=1.e-16))


def angular(info, i, j):
    faces = np.asarray(info['faces'])
    unit = spacing.geometry.chart(faces).xyz[faces]
    centres = unit.sum(axis=1)
    centres /= np.linalg.norm(centres, axis=1)[:, None]
    radius = sqrt(len(unit)*6*sqrt(3)/(16*pi))
    axis = centres[i]-centres[j]
    separation = np.linalg.norm(axis)
    axis /= separation
    left, right = unit[i]@axis, unit[j]@axis
    if left.min() <= 0 or right.max() >= 0:
        raise ValueError('supporting plane does not separate the patches')
    lower = radius*(left.min()-right.max())
    corners = radius*np.linalg.norm(unit[i, :, None]-unit[j, None, :], axis=-1)
    m, n = np.unravel_index(corners.argmin(), corners.shape)
    lengths = dict(centres=float(radius*separation), lower=float(lower), vertices=float(corners[m,n]))
    return radius, centres, lengths, [int(faces[i,m]), int(faces[j,n])]


def sky(centres, i, j, radius, k):
    """Predictions in one stationary receiver's local angular and radar frame."""
    target = np.arange(len(centres)) != i
    observer = centres[i]
    points = centres[target]
    tangent = points-np.outer(points@observer, observer)
    inward = 1-points@observer
    lapse = 1/hypot(1, k*radius)
    angles = np.arctan2(lapse*np.linalg.norm(tangent, axis=1), inward)
    ranges = 2*np.arcsinh(k*radius*np.sqrt(inward/2))/k
    n = int(np.flatnonzero(np.flatnonzero(target)==j)[0])
    return dict(observer=i, other=j, lapse=lapse, radar=float(ranges[n]),
                echo=float(2*ranges[n]), bearing=float(angles[n]),
                maximum_angle=float(max(angles)), maximum_range=float(max(ranges)))


def evidence(key, spec):
    info, tape, signs, receipts = spacing.receive(HERE/'records'/key)
    if receipts != spec['receipts']:
        raise ValueError('different sealed records')
    i, j = [d['receiver'] for d in receipts]
    stop = info['passes']
    codes = spacing.sphere._codes(info)
    table = dict(flood=spacing.sphere._flood(info['neighbors']))
    sources = [dict(home=k, neighbors=peers) for k, peers in enumerate(info['neighbors'])]
    dist = radar.seal_clock.distances(info['neighbors'])
    gap = int(dist[i,j])
    mesh = spacing.reader.layout(info)
    rows = []
    for receipt, sender in zip(receipts, (j,i), strict=True):
        home = receipt['receiver']
        _, routes = delivery.receive(table, sources, home)
        ids = np.asarray([t for src,t,_ in sorted(routes)])
        if (not np.array_equal(ids, dist[home]) or ids[sender] != gap
                or receipt['last_receipt'] != stop+max(ids) or receipt['last_repair'] != stop):
            raise ValueError('arrival mismatch')
        parent = next(peer for src,t,peer in routes if src==sender)
        edge = int(np.flatnonzero((mesh.pair == sender).any(axis=1))[0])
        rows.append(dict(origin=sender, sent=stop, last_triple=codes[sender,-3:].tolist(),
                         edge=edge, closing=float(tape['close'][-1, edge]),
                         hand=int(signs[-1, sender]), through=parent, receiver=home,
                         arrived=stop+gap, seal=receipt['local_sha256']))
    radius, centres, lengths, vertices = angular(info, i, j)
    times = {}
    for name, u in paired.RATES.items():
        k = 2*pi*u
        frames = [sky(centres,a,b,radius,k) for a,b in ((i,j),(j,i))]
        times[name] = dict(HP_if_geodesic=k,
                           log10_reach=(-k*stop+log(-expm1(-gap*k))-log(k))/log(10),
                           stationary=frames)
    limits = {k:ceiling(v, stop, gap) for k,v in lengths.items()}
    # Let the decisive information be available a whole period earlier.
    early = ceiling(lengths['lower'], stop-1, gap+1)
    slow = budget(1.e-4, stop, gap)
    return dict(records=rows, active_sha256=receipts[0]['active_sha256'],
                radius=radius, gap=gap, lengths=lengths, vertices=vertices,
                max_HP=limits, early_limit=early, slow_capacity=slow, clocks=times)


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    return {key:evidence(key, spec) for key,spec in manifest.items()}


if __name__ == '__main__':
    result = report()
    (HERE/'inboxes.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    for key, row in result.items():
        print(key, row['max_HP'], row['slow_capacity'], row['early_limit'])
