"""A symmetric angular chart and two clock predictions obtained without hand signs."""
import json
from math import asinh, log, pi, sqrt

import numpy as np

from . import clock, seal, shell, spacing
from .clock import HERE, LOW, RHO

# Original coefficients 1, 1, 4, 2, 2 on the indicated five orbits.
# One rounded proposal from minimizing the largest adjacent chord.
WEIGHT = {((1, 1, 10), 1): 1.14568284,
          ((1, 4, 7), 1): 1.05281429,
          ((1, 4, 7), 4): 4.22360437,
          ((2, 2, 8), 2): 2.34592638,
          ((2, 5, 5), 2): 2.18006659}


def axes(info):
    f = np.asarray(info['faces'])
    sides = np.unique(np.sort(np.vstack([f[:, [i, i-1]] for i in range(3)]), axis=1), axis=0)
    p, neighbours = spacing.geometry._labels(f, sides, 4)
    xyz, _ = spacing.geometry._frame(p, neighbours)
    roots = xyz[p.max(1) == 4]
    mass = p[f].sum(1)
    v = mass.astype(float)
    for i, row in enumerate(mass):
        orbit = tuple(sorted(row[row > 0]))
        for j in np.flatnonzero(row):
            v[i, j] = WEIGHT.get((orbit, row[j]), row[j])
        # Verify that the direction lies inside its actual triangle.
        keep = row > 0
        bary = np.linalg.solve(p[f[i]][:, keep].T.astype(float), v[i, keep])
        if min(bary) <= 0:
            raise ValueError('wrong patch')
    u = v @ roots
    return u/np.linalg.norm(u, axis=1)[:, None], mass > 0


def recenter(unit, scale, k, who):
    """Hyperbolic isometry for null delays. Lapses change in this reading."""
    z = k*scale
    reference = unit[who]
    t = sqrt(1+z*z)
    x = z*unit
    proj = x @ reference
    times = t*t-z*proj
    spatial = x+((t-1)*proj-z*t)[:, None]*reference
    if (np.max(abs(times**2-(spatial*spatial).sum(1)-1)) > 1.e-7 or
            np.linalg.norm(spatial[who]) > 1.e-8):
        raise ArithmeticError('bad central clock')
    return times, spatial


def check(key):
    info, tape, signs, receipts = spacing.receive(HERE/'records'/key)
    spec = json.loads((HERE/'manifest.json').read_bytes())[key]
    if receipts != spec['receipts']:
        raise ValueError('incorrect delivery')
    mesh = spacing.reader.layout(info)
    u, support = axes(info)
    adjacent = np.linalg.norm(np.diff(u[mesh.pair], axis=1)[:, 0], axis=1)
    i, j = np.nonzero((support.astype(int) @ support.T) == 3)
    diameter = np.linalg.norm(u[i]-u[j], axis=1).max()
    scale = sqrt(mesh.n*6*sqrt(3)/(16*pi))
    first = 2*shell.lower_rate(scale*max(adjacent))
    second = max(first, shell.lower_rate(scale*diameter/2))
    selected = json.loads((HERE/'shell.json').read_bytes())[key]['tests']
    affected = [shell.radius(r['affected']['homes'], u, scale)['required_kappa'] for r in selected]
    # A shift to a receiver changes the rate assigned to every other home.
    times, points = recenter(u, scale, second, 0)
    i, j = mesh.pair.T
    dot = times[i]*times[j]-(points[i]*points[j]).sum(1)
    if np.max(abs(np.arccosh(dot)/second-2*np.arcsinh(second*scale*adjacent/2)/second)) > 1.e-8:
        raise ArithmeticError('changed optical delays')
    d = clock.design(info, tape['lo'][:clock.STOP]-tape['hi'][:clock.STOP], signs[:clock.STOP])
    last = seal.read(key, spec)[0]
    def loss(data, x):
        return clock.score(data, LOW, LOW*RHO)-clock.score(data, x, x*RHO)
    def test(k):
        x = k*log(3)/(2*pi)
        active = loss(d, x)
        return dict(kappa=k, low=x, active=active, with_centre=active+loss(last[:1], x),
                    with_every_seal=active+loss(last, x),
                    missed_affected=sum(a > k+1.e-9 for a in affected),
                    central_roundtrip=2*asinh(k*scale)/k)
    return dict(edge_range=[float(min(adjacent)), float(max(adjacent))],
                nominal_maximum=2*asinh(shell.KAPPA*scale*max(adjacent)/2)/shell.KAPPA,
                parent_diameter=float(diameter), edge_clock=test(first), pair_clock=test(second),
                minimum_recentered_lapse=float(1/max(times)))


if __name__ == '__main__':
    out = {}
    for key in json.loads((HERE/'manifest.json').read_bytes()):
        if key.startswith('L2'):
            out[key] = check(key)
            print(key, out[key]['edge_clock'], out[key]['pair_clock'], flush=True)
    (HERE/'bearings.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
