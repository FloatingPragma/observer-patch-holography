"""Bounds on an early return using a late chain of the same recorded imports."""
import json
from math import exp, expm1, log, log1p, pi
from types import SimpleNamespace

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.csgraph import shortest_path

from ..unison_loom import cutoff_dimension, cutoff_events, reader, balance, phase_copies
from ..unison_dwell.read import receive
from .clock import HERE
from .seal import seal_clock


def routes(mesh):
    """Allow all the written contacts and corners to relay within the write."""
    reachable = np.eye(mesh.n, dtype=bool)
    for edges in mesh.visits:
        a, b = mesh.pair[edges].T
        reachable[a] = reachable[b] = reachable[a] | reachable[b]
    owner, _ = phase_copies.holders(mesh)
    step = reachable.T @ (owner.T @ owner)
    return shortest_path(step | step.T, directed=False, unweighted=True)


def limit(length, m, alpha):
    """Observer 0's late 2m-import budget and early radar prediction."""
    first = length-2*m
    if first <= 2:
        raise ValueError('need a later return')
    def fraction(a):
        return exp(-(first-2)*a)*(-expm1(-2*m*a))
    threshold = brentq(lambda a: sum(exp(-a*j) for j in range(first-2, length-2))-1,
                       0, 5)
    return dict(send=first, end=length, if_missed_max_HP=threshold,
                direct_max_writes=-log1p(-fraction(alpha))/alpha)


def evidence(key, row, angle_floor):
    info, _, signs, receipts = receive(HERE/'records'/key)
    if receipts != row['receipts']:
        raise ValueError('changed inbox')
    mesh = reader.layout(info)
    dist = seal_clock.distances(info['neighbors'])
    cert = cutoff_dimension.proof(dist)
    opposite = np.array(cert['opposite'])
    broad = routes(mesh)
    if broad[np.arange(mesh.n), opposite].min() < 3:
        raise ArithmeticError('unexpected shortcut')
    # A suggested placement is a calibration. Test it on this law's packets.
    chart = json.loads((cutoff_events.HERE/'cutoff_events.json').read_bytes())[key]
    sites = np.array(chart['sites'], dtype=np.int64)
    d = SimpleNamespace(mesh=mesh, C=balance.loops(info, balance.design(info)[0]))
    links = {}
    for kind, arrows in cutoff_events.edges(d).items():
        i, j, crosses = arrows.T
        delta = sites[j]-sites[i]
        dt = crosses*cutoff_events.PERIOD+delta[:, 3]
        gap = dt**2-(delta[:, :3]**2).sum(1)
        if min(dt) <= 0 or min(gap) <= 0:
            raise ArithmeticError('outside cone')
        links[kind] = [len(i), int(min(dt)), int(min(gap))]
    xyz = sites[:mesh.n, :3]
    if (np.any(sites[:mesh.n, 3]) or min(sites[mesh.n:, 3]) <= 0 or
            max(sites[mesh.n:, 3]) >= cutoff_events.PERIOD or
            ((xyz-xyz[opposite])**2).sum(1).min() <= (2*cutoff_events.UNIT)**2):
        raise ArithmeticError('incorrect opposite pair or boundary')
    length = len(signs)
    for q, b in [(999, 1000000), (1000, 1000000), (1001, 840000)]:
        if not 840000*1000**(length-1) <= b*q**(length-1) <= 1000000*1000**(length-1):
            raise ArithmeticError('incorrect scale history')
    alpha = 2*pi*angle_floor/log(3)
    # Select by written edges and route availability alone.
    order = sorted((int(m), h) for h, m in enumerate(dist[0])
                   if broad[0, h] > 2 and 2*m < length-2)
    m, target = order[0]
    path = [0]
    while path[-1] != target:
        i = path[-1]
        path.append(min(j for j in info['neighbors'][i] if dist[j, target] < dist[i, target]))
    witness = limit(length, m, alpha)
    witness.update(home=target, path=path, broad_hops=int(broad[0, target]))
    far, _ = order[-1]
    return dict(receivers=[r['receiver'] for r in receipts], alpha_floor=alpha,
                links=links, route_candidates=len(order), nearest=witness,
                furthest_hops=far, furthest=limit(length, far, alpha),
                opposite=int(opposite[0]), cycles=len(cert['cycles']),
                example_vector=((xyz[target]-xyz[0])/cutoff_events.UNIT).tolist())


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    return {key: evidence(key, v, json.loads((HERE/('intervals-'+key+'.json')).read_bytes())
                         ['low_high_box'][0][0]) for key, v in manifest.items() if key.startswith('L2')}


if __name__ == '__main__':
    out = report()
    (HERE/'radar.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    for k, v in out.items():
        print(k, v['nearest'], v['furthest_hops'], v['furthest']['direct_max_writes'])
