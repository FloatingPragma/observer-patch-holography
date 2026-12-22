"""A necessary conformal-flatness comparison on a fixed round optical lift."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..unison import reader
from ..unison.round_screen import geometry
from .read import clock, likelihood, matrices, receive
from .reserve import replay


def dipole(c, d):
    basis = np.column_stack((np.ones_like(c.area), c.xyz))
    weights = np.sqrt(c.area)
    fit = np.linalg.lstsq(weights[:, None]*basis, weights[:, None]*d.T, rcond=None)[0]
    reconstructed = (basis @ fit).T
    lower = fit[0]-np.linalg.norm(fit[1:], axis=0)
    if min(lower) <= 0:
        raise ValueError('dipole lapse not positive')
    rms = np.sqrt((d-reconstructed)**2 @ c.area / c.area.sum())
    return reconstructed, rms, lower


def audit(root, trial, decode=replay):
    log, data, signs, receipts = receive(root/trial['key'])
    if receipts != trial['receipts']:
        raise ValueError('different delivery')
    c = geometry.chart(log['faces'])
    G, m2 = matrices(c)
    r = data['rate'][:, :, 1]
    d = decode(c, r)
    thin, rms, lower = dipole(c, d)
    flow = reader.verify(log, dict(lo=data['lo'], hi=data['hi'], rate=r, close=data['close']))[0]
    alternative = likelihood(r, flow@G, G, m2, thin, c.edges, action=True, curvature=True)
    losses = clock(signs, thin[:, log['faces']].mean(axis=2))
    late = slice(len(r)//2, None)
    original = trial['scores']['reserve']
    return dict(key=trial['key'], active=receipts[0]['active_sha256'],
                lower=float(min(lower)), max_rms=float(max(rms)), rms=rms.tolist(),
                late_gain=float((original['log_rate'][late]-alternative[late,0]).sum()),
                early_gain=float((original['log_rate'][:len(r)//2]-alternative[:len(r)//2,0]).sum()),
                signs=int(sum(losses[late,0])), sign_loss=float(sum(losses[late,1])),
                log_projection=alternative[:,0].tolist())


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    path = Path(__file__)
    baseline = json.loads(path.with_name('reserve.json').read_text())
    rows = [audit(args.root, trial) for trial in baseline['trials']]
    obj = dict(gain=sum(r['late_gain'] for r in rows), max_rms=max(r['max_rms'] for r in rows),
               brier=sum(r['sign_loss'] for r in rows)/sum(r['signs'] for r in rows))
    print(obj)
    path.with_suffix('.json').write_text(json.dumps(dict(**obj, trials=rows), indent=2, allow_nan=False)+'\n')
