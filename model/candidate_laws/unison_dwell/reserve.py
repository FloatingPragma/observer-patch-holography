"""Local monotone share. Replay needs the delivered rate column and chart only."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..chime import memory
from ..unison import reader, versions
from ..unison.round_screen import geometry, law
from .action import BOOKINGS
from .curvature import Conformal
from .law import busy, settle
from .local import motion
from .read import clock, likelihood, matrices, receive

FRESH = [(l, s+200) for l, s in BOOKINGS]


def advance(c, d, bits):
    """One simultaneous nearest-neighbour comparison. No elliptic solve."""
    a, b = c.edges.T
    def incoming(values):
        return (np.bincount(a, weights=c.weight*values[b], minlength=len(d))
                + np.bincount(b, weights=c.weight*values[a], minlength=len(d)))
    pin = 1.5*c.area/(4*c.radius**2)
    return np.minimum(d, (pin*(1-bits/2)+incoming(d))/(pin+incoming(np.ones_like(d))))


class Reserve(Conformal):
    def open(self, log, edges=None):
        result = super().open(log, edges)
        if edges is not None:
            self.d = np.ones_like(self.chart.area)
        return result

    def share(self):
        return self.d

    def measure(self, count):
        return versions.THETA*self.d[self.faces].mean(axis=1), self.bits[self.faces]

    def commit_rate(self, rate):
        super().commit_rate(rate)
        if self.enabled:
            self.d = advance(self.chart, self.d, self.bits)


def replay(c, rate):
    # Independent dense recurrence from the packet-derived chart.
    G, pin = matrices(c)
    L = G.T @ G
    W = -L * np.sqrt(c.area[:, None]*c.area[None, :])
    np.fill_diagonal(W, 0.)
    weight = pin*c.area
    cost = W.sum(axis=1)+weight
    d = np.ones_like(rate)
    for t in range(1, len(d)):
        proposal = (W@d[t-1]+weight*(1-busy(rate[t-1])/2))/cost
        d[t] = np.minimum(d[t-1], proposal)
    return d


def check(c, d):
    a, b = c.edges.T
    pin = 1.5/(4*c.radius**2)
    degree = np.bincount(c.edges.ravel(), weights=np.repeat(c.weight, 2))/c.area
    minimum, upper = [], []
    for row in d:
        correction = memory.divergence(c.weight*(row[a]-row[b]), c.edges, c.area)/np.sqrt(c.area)
        potential = pin*row + correction/4
        if (row.min() < .5-1e-12 or row.max() > 1+1e-12 or
                np.any(correction < pin*(.5-row)-1e-12)):
            raise ArithmeticError('failed monotone bound')
        minimum.append(float(potential.min()/pin))
        upper.append(float(law.H**2*np.max(2*degree+potential)))
    return dict(min_ratio=min(minimum), max_step_bound=max(upper))


def audit(folder, decode=replay, verify=check):
    log, data, signs, receipts = receive(folder)
    if 0 in log['final_loads'] and 2 in log['final_loads']:
        raise ValueError('incomplete')
    if data['rate'][:, :, 3].any():
        raise ValueError('launch')
    c = geometry.chart(log['faces'])
    G, pin = matrices(c)
    r = data['rate'][:, :, 1]
    T = len(r)
    faces = np.array(log['faces'])
    decision = np.zeros_like(r)
    decision[1:] = busy(r[:-1])
    if not np.array_equal(decision[:, faces], data['lab']):
        raise ValueError('decision mismatch')
    d = decode(c, r)
    if decode is replay and np.any(np.diff(d, axis=0)>0):
        raise ValueError('increased share')
    flow = reader.verify(log, dict(lo=data['lo'], hi=data['hi'], rate=r,
                                    close=data['close']))[0]
    impulse = flow@G
    average = (d @ c.area)/c.area.sum()
    controls = dict(reserve=d, fixed=np.ones_like(d), opposite=d[:, c.opposite],
                    common=np.broadcast_to(average[:, None], d.shape), omitted=d)
    scores = {}
    edge = memory.chart(log)[2][0, 0]
    delta = data['close'][:, edge] - .5*(data['lo'][:, edge]+data['hi'][:, edge])
    for name, share in controls.items():
        rate = likelihood(r, impulse, G, pin, share, c.edges, action=True,
                          curvature=name!='omitted')
        hand = clock(signs, share[:, faces].mean(axis=2))
        error = delta - law.H*((share*r)@G[edge])
        var = 2/law.S + law.S/2*(G[edge]@G[edge]) + law.H**2/(2*law.S)*((share**2)@(G[edge]**2))
        u, signed = motion(delta, r, G[edge], 1-share, 1.)
        np.testing.assert_allclose(u**2, error**2/var, atol=1e-13)
        scores[name] = dict(signed=signed.tolist(), log_rate=rate[:, 0].tolist(), chi=rate[:, 1].tolist(),
                            loss=hand[:, 1].tolist(), edge_chi=(error**2/var).tolist())
    return dict(key=folder.name, writes=T, strict=log['strict_repairs'], receipts=receipts,
                share_mean=average.tolist(), final_range=[float(d[-1].min()),float(d[-1].max())],
                probes=hand[:, 0].astype(int).tolist(), scores=scores, **verify(c,d))


def run(root, bookings=FRESH, decode=replay, verify=check):
    trials = []
    for l,s in bookings:
        row = audit(root/f'L{l}-{s}', decode, verify)
        trials.append(row)
        print(row['key'], row['writes'], row['max_step_bound'], flush=True)
    def held(name, field):
        return np.concatenate([r['scores'][name][field][r['writes']//2:] for r in trials])
    count = sum(sum(r['probes'][r['writes']//2:]) for r in trials)
    summary = {name:dict(log_rate=float(held(name,'log_rate').sum()),
                         chi=float(held(name,'chi').mean()),
                         brier=float(held(name,'loss').sum()/count),
                         signed_z=float(held(name,'signed').sum()/np.sqrt(len(held(name,'signed')))),
                         home0_edge_chi=float(held(name,'edge_chi').mean()))
               for name in trials[0]['scores']}
    return dict(trials=trials, held_signs=count, held=summary)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('root', type=Path)
    ap.add_argument('--generate', action='store_true')
    args = ap.parse_args()
    if args.generate:
        for level, seed in FRESH:
            settle(level, seed, True, args.root, cls=Reserve)
    result = run(args.root)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['held_signs'], result['held'])
