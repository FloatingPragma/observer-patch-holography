"""A discretization of the conformal curvature term for a prescribed lapse."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from ..chime import memory
from ..unison import reader
from ..unison.round_screen import geometry, law
from .action import Action, BOOKINGS
from .law import settle, busy
from .read import likelihood, receive, matrices

CURVED = [(l, s+100) for l,s in BOOKINGS]


class Conformal(Action):
    def kick(self, x, p, count, first):
        c = self.chart
        d = self.share()
        a, b = c.edges.T
        # L approximates minus the spatial Laplacian times the squared speed.
        Ld = memory.divergence(c.weight*(d[a]-d[b]), c.edges, c.area)/np.sqrt(c.area)
        p -= (law.H/2)*(Ld/4)*x
        return super().kick(x, p, count, first)


def stability(surface, d, G, m2):
    area = surface.area
    U = np.sqrt(area)
    a, b = surface.edges.T
    V = (G.T @ (G @ (U*d)))/(4*U)
    K = G.T @ (G*((d[a]+d[b])/2)[:, None]) + np.diag(m2*d + V)
    # Diagonal drift is positive, hence congruence preserves the inertia.
    omega2 = eigvalsh(np.sqrt(d)[:, None]*K*np.sqrt(d))
    witness = U*np.where(d==1., 1., 1.2)
    mixed = float(surface.weight[d[a]!=d[b]].sum())
    form = float(m2*(d @ (witness*witness)) - mixed/40)
    if abs(witness @ K @ witness - form) > 1e-8:
        raise ValueError('inconsistent Rayleigh witness')
    return [float(omega2[0]), float(omega2[-1]), form]


def run(root):
    trials = []
    for level, seed in BOOKINGS+CURVED:
        key = f'L{level}-{seed}'
        log, data, _, receipts = receive(root/key)
        if (0 in log['final_loads'] and 2 in log['final_loads']) or data['rate'][:, :, 3].any():
            raise ValueError('unfinished or launched')
        surface = geometry.chart(log['faces'])
        G, m2 = matrices(surface)
        rate = data['rate'][:, :, 1]
        flow = reader.verify(log, dict(lo=data['lo'], hi=data['hi'], rate=rate,
                                       close=data['close']))[0]
        drive = flow @ G
        shares = np.ones_like(rate)
        shares[1:] -= busy(rate[:-1])/2
        if not np.array_equal(2*(1-shares[:, log['faces']]), data['lab']):
            raise ValueError('share mismatch')
        scores = [likelihood(rate, drive, G, m2, shares, surface.edges, action=True,
                             curvature=flag) for flag in (False, True)]
        test = np.array([stability(surface, d, G, m2) for d in shares])
        late = slice(len(rate)//2, None)
        row = dict(key=key, curved=(level, seed) in CURVED, writes=len(rate), receipts=receipts,
                   strict=log['strict_repairs'], min_max_form=test.tolist(),
                   negative=int(sum(test[:, 0]<-1e-10)), near_zero=int(sum(abs(test[:, 0])<=1e-10)),
                   witness=int(sum(test[:, 2]<-1e-10)),
                   late_gain=float((scores[1][late, 0]-scores[0][late, 0]).sum()),
                   late_chi=[float(r[late, 1].mean()) for r in scores])
        trials.append(row)
        print(key, row['writes'], row['negative'], row['witness'], round(row['late_gain'], 3), flush=True)
    return trials


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('root', type=Path)
    ap.add_argument('--generate', action='store_true')
    args = ap.parse_args()
    if args.generate:
        for level, seed in CURVED:
            settle(level, seed, True, args.root, cls=Conformal)
    result = run(args.root)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
