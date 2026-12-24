"""Try a common bulk origin of the two recorded reports in a static de Sitter chart."""
from itertools import combinations
import json
from math import asinh, log, pi, sqrt

import numpy as np
from scipy.optimize import brentq

from . import patches, spacing
from .clock import HERE, LOW

KAPPA = 2*pi*LOW/log(3)


def centre(x):
    """Minimum enclosing ball of unit vectors. Return a checked convex support."""
    for size in (2, 3):
        ids = np.array(list(combinations(range(len(x)), size)))
        if not len(ids):
            break
        y = x[ids]
        if size == 2:
            v = y.mean(axis=1)
        else:
            normal = np.cross(y[:, 1]-y[:, 0], y[:, 2]-y[:, 0])
            keep = (normal*normal).sum(1) > 1.e-18
            normal, y, ids = normal[keep], y[keep], ids[keep]
            v = normal*(normal*y[:, 0]).sum(1)[:, None]/(normal*normal).sum(1)[:, None]
        # Projection onto the affine hull. The support must enclose the centre.
        ok = (x @ v.T).min(axis=0) >= (v*v).sum(1)-1.e-11
        for i in np.flatnonzero(ok):
            weights = np.linalg.lstsq(np.column_stack([y[i], np.ones(size)]).T,
                                      np.r_[v[i], 1.], rcond=None)[0]
            if min(weights) < -1.e-10:
                continue
            if (abs(weights.sum()-1) > 1.e-10 or np.linalg.norm(weights @ y[i]-v[i]) > 1.e-10
                    or np.linalg.norm(v[i]) < 1.e-6):
                raise ArithmeticError('invalid supporting points')
            return v[i], ids[i], weights
    raise ArithmeticError('need a different hemisphere check')


def future(mesh):
    """All homes reachable by the end of the write via later ordered contacts."""
    seen = np.eye(mesh.n, dtype=bool)
    masks = np.zeros((len(mesh.pair), mesh.n), bool)
    for edges in reversed(mesh.visits):
        a, b = mesh.pair[edges].T
        masks[edges] = seen[a] | seen[b]
        seen[a] = seen[b] = masks[edges]
    return masks


def lower_rate(r):
    # For an optimal bulk source the farthest delay is asinh(k*r)/k.
    return 0. if r <= 1 else float(brentq(lambda k: asinh(k*r)/k-1, 1.e-6, 20))


def radius(homes, points, scale):
    x = points[homes]
    v, support, weights = centre(x)
    c = np.linalg.norm(v)
    r = sqrt(1-c*c)*scale
    return dict(homes=[int(i) for i in homes], centre=v.tolist(),
                support=np.array(homes)[support].tolist(), weights=weights.tolist(),
                flat=r, bulk=asinh(KAPPA*r)/KAPPA,
                surface=2*asinh(KAPPA*scale*sqrt((1-c)/2))/KAPPA,
                required_kappa=lower_rate(r))


def chart(key):
    info, tape, signs, receipts = spacing.receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong archive')
    mesh = spacing.reader.layout(info)
    f = np.array(info['faces'])
    directions = spacing.geometry.chart(f).xyz[f].sum(1)
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    # Equate total gauge area to shell area, preserving the ordinary clock period.
    unit = sqrt(mesh.n*3*sqrt(3)/(16*pi))
    scale = unit*sqrt(2)
    chi = asinh(KAPPA*scale)
    fixed = future(mesh)
    codes = spacing.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    inputs = json.loads((HERE/'patches.json').read_bytes())[key]['rows']
    by_seam, rows = {}, []
    for write, bit, gap, edge, i, j, responses in inputs:
        k = write-1
        bits = tape['lo'][k] > tape['hi'][k]
        opening = np.array(info['initial_loads']) if not k else codes[:, k-1, 2]//3 % 3
        changed = bits.copy()
        changed[edge] = not bits[edge]
        other = patches.replay(mesh, opening, changed[None])[0]
        mask = np.any(other != codes[:, k], axis=1)
        if (not mask[[i, j]].all() or (mask & ~fixed[edge]).any() or int(bits[edge]) != bit
                or other[[i, j]].tolist() != responses[1-bit]):
            raise ValueError('different question')
        if edge not in by_seam:
            by_seam[edge] = radius(np.flatnonzero(fixed[edge]), directions, scale)
        rows.append(dict(write=write, edge=edge, squared_gap=gap/4,
                         pair=radius([i, j], directions, scale),
                         affected=radius(np.flatnonzero(mask), directions, scale)))
    summaries = {}
    for label in ('pair', 'affected', 'fixed'):
        answers = [by_seam[r['edge']] if label == 'fixed' else r[label] for r in rows]
        summaries[label] = dict(total=len(answers),
            **{case: dict(fit=sum(a[case] <= 1 for a in answers),
                          worst=max(a[case] for a in answers)) for case in ('bulk', 'flat', 'surface')},
            minimum_kappa=max(a['required_kappa'] for a in answers))
    chord = np.linalg.norm(np.diff(directions[mesh.pair], axis=1)[:, 0], axis=1)
    hop = 2*np.arcsinh(KAPPA*scale*chord/2)/KAPPA
    return dict(kappa=KAPPA, radius_in_local_periods=scale, shell_rate=1/np.cosh(chi),
                central_one_way_in_writes=chi/KAPPA, central_minimum_kappa=lower_rate(scale),
                shell_neighbours_over_one=int((hop > 1).sum()), shell_neighbours=len(hop),
                largest_hop=float(hop.max()), summary=summaries, sources=by_seam, tests=rows)


if __name__ == '__main__':
    keys = json.loads((HERE/'manifest.json').read_bytes())
    out = {k: chart(k) for k in keys if k.startswith('L2')}
    for k, r in out.items():
        for label, x in r['summary'].items():
            print(k, label, x['total'], *(x[t]['fit'] for t in ('bulk', 'flat', 'surface')),
                  round(x['bulk']['worst'], 5), round(x['minimum_kappa'], 5))
    (HERE/'shell.json').write_text(json.dumps(out, separators=(',', ':'), allow_nan=False)+'\n')
