"""Clock bounds at the actual emitters and relay witnesses, through label 44."""
import json
from math import e, log, pi

import numpy as np

from . import clock, launch_radius, round_trip as rt
from .clock import HERE, LOW, RHO


def signs(info, tape, readings, p):
    contrast = (tape['lo']-tape['hi'])[:clock.STOP]
    d = clock.design(info, contrast, readings[:clock.STOP])
    d = d[d['write'] <= rt.END]
    origin, age = launch_radius.starts(info, rt.END)
    if not np.array_equal(age, d['age']):
        raise ValueError('wrong path origin')
    homes = np.r_[p['home'], p['mesh'].pair[p['edges'], 0]]
    if len(set(homes)) != 4:
        raise ValueError('repeated witness')
    return homes, [d[origin == i] for i in homes]


def upper_loss_likelihood(d, lo, hi):
    """Upper bound for log likelihood on per-reading intervals of low angle."""
    mid = (lo+hi)/2
    p, dp = launch_radius.chance(d, mid)
    r = RHO*d['age']*(hi-lo)/4
    upper = np.minimum(1., p+abs(dp)*(hi-lo)/2+2*r*r+1.e-10)
    return float(np.log(upper).sum())


def all_turns(d, distance, count=512):
    """A station at optical distance at least distance in central periods."""
    max_angle = log(3)/(pi*e*distance)
    q = np.log(launch_radius.chance(d, LOW)[0]).sum()
    edges = np.linspace(0., max_angle, count+1)
    best = max(upper_loss_likelihood(d, a, b) for a, b in zip(edges[:-1], edges[1:], strict=True))
    return dict(minimum_distance=float(distance), max_angle=max_angle, lower_gain=float(q-best))


def free_scale(d, radius):
    """At nominal centre rate, retain every possible common K >= 0."""
    ref = float(np.log(launch_radius.chance(d, LOW)[0]).sum())
    grid = np.linspace(0., 5., 2049)
    theta = LOW/np.cosh(grid[:, None]*radius)
    keep = []
    for j in range(len(grid)-1):
        bound = upper_loss_likelihood(d, theta[j+1], theta[j])
        if ref-bound <= log(20)+1.e-7:
            keep.append(float(grid[j+1]))
    tail = ref-upper_loss_likelihood(d, 0., theta[-1])
    return dict(upper=max(keep) if tail > log(20)+1.e-7 else None, tail=tail)


def station(d):
    result = dict(count=len(d), stopped=float(launch_radius.logloss(d, 0.).sum()),
                  elapsed=int(d['age'].sum()), writes=d['write'].tolist(), ages=d['age'].tolist(),
                  receiver=d['receiver'].tolist(), plus=d['plus'].tolist())
    if len(d) and not np.array_equal(d['age'].cumsum(), d['write']):
        raise ValueError('uncovered reset')
    return result


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    histories = {}
    data, radii = [], []
    for key, v in book.items():
        info, tape, observed = rt.receive(key, v['receipts'])
        _, p = rt.prepare(info, tape['lo']-tape['hi'])
        if p is None:
            continue
        homes, paths = signs(info, tape, observed, p)
        rows = [dict(home=int(h), **station(d)) for h, d in zip(homes, paths, strict=True)]
        for i, d in enumerate(paths[1:]):
            radius = float(min(p['inward'][i]))
            rows[i+1]['turns'] = all_turns(d, radius-.5)
            data.append(d)
            radii.extend([radius]*len(d))
        histories[key] = rows
    d, r = np.concatenate(data), np.array(radii)
    h = 2*pi*LOW/log(3)
    gains = {}
    for label, k in [('small', .0001), ('modular', h)]:
        gains[label] = float(launch_radius.logloss(d, LOW/np.cosh(r*k)).sum())
    gains['stopped'] = float(launch_radius.logloss(d, 0.).sum())
    gains['turns'] = sum(row['turns']['lower_gain'] for rows in histories.values() for row in rows[1:])
    emitters = [rows[0] for rows in histories.values()]
    return dict(histories=histories, senders=dict(count=sum(v['count'] for v in emitters),
                stopped=sum(v['stopped'] for v in emitters)), witnesses=len(d), gains=gains,
                free=free_scale(d, r))


if __name__ == '__main__':
    result = report()
    (HERE/'relay_hand.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print({k: v for k, v in result.items() if k != 'histories'})
