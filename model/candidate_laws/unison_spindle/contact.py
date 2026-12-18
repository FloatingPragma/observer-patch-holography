"""Check other measurements of the proposed thermal pair on the first write."""
import json
from math import sqrt

import numpy as np
from scipy.stats import chi2

from . import clock, paired, spacing, thermal, winding
from .clock import HERE, LOW, RHO
from ..unison_loom import surface


def paths(info, basis):
    """Coefficients of one shared opening fluctuation on every carried hand."""
    mesh = spacing.reader.layout(info)
    words = spacing.sphere._codes(info)[:, :3].astype(int)
    active = np.zeros(mesh.n, bool)
    rows = np.zeros_like(basis['P'][:mesh.n])
    for group in mesh.visits:
        left = mesh.pair[group, 0]
        code = words[left, mesh.slot[group, 0]]
        swap = ((code//27 != code//3 % 3) & ((code//27+code//9 % 3) % 2 == 1))
        edges = group[swap]
        i, j = mesh.pair[edges].T
        a = basis['P'][edges]*5/6
        rows[i], rows[j] = rows[j]-a, rows[i]+a
        active[i] = active[j] = True
    return active, rows


def moments(base, cross, w, r):
    """Exact score moments after averaging a common standard Gaussian vector."""
    diagonal = np.einsum('ij,ij->i', r, r)
    mu = base+cross.real*np.exp(-diagonal/2)

    def kernel(row):
        return np.exp(-.5*np.einsum('ijk,ijk->ij', row, row))

    x, y = cross[:, None], cross[None]
    plus = kernel(r[:, None, :]+r[None, :, :])
    minus = kernel(r[:, None, :]-r[None, :, :])
    cov = .5*(x*y*plus + x*y.conj()*minus).real - np.outer(mu-base, mu-base)
    np.fill_diagonal(cov, mu*(1-mu))
    if min(mu) < -1.e-10 or max(mu) > 1+1.e-10:
        raise ValueError('invalid sign probability')
    return dict(mean=float(w@(mu-base)), variance=float(w@cov@w))


def trial(key, spec):
    info, tape, signs, pair = spacing.receive(HERE/'records'/key)
    if pair != spec['receipts']:
        raise ValueError('incorrect active packets')
    b = surface.frame(info)
    active, responses = paths(info, b)
    d = clock.observations(key, pair)
    d = d[(d['write']==1) & ~d['stay']]
    if (not np.array_equal(d['receiver'], np.flatnonzero(active))
            or not np.all(d['age'] == 1)):
        raise ValueError('missing first exchange')
    first = d['poly'][:, 0]+d['poly'][:, 1]*np.exp(-1j*LOW)
    second = d['high']*np.exp(-1j*RHO*LOW)
    base = abs(first)**2+abs(second)**2
    cross = 2*first*second.conj()
    w = cross.real
    measured = float(w@(d['plus'].astype(float)-base))
    # A matched closing and next opening use no nonlinear link forecast.
    difference = (tape['close'][0]-(tape['lo'][1]+tape['hi'][1])/2)@b['P']
    theta = 2*np.arcsin(b['k']/6)
    var_x, var_p = np.array([np.diag(thermal.field.quiet(k)) for k in b['k']]).T
    controls = {}
    for name, u in paired.RATES.items():
        phase = winding.slip(int(name[1:])) if name != 'ordinary' else 0.
        c = cross*np.exp(1j*phase)
        g2 = np.exp(-theta/u)
        quiet = 1/(6*np.tanh(theta/(2*u)))
        difference_scale = -np.expm1(-theta/u)/6
        field_x = var_x*quiet
        rows = {}
        for label, value in (('given', 0.), ('one_side', field_x),
                             ('one_after_meter', field_x+1/12),
                             ('paired', var_x*difference_scale+3*difference_scale**2)):
            rows[label] = moments(base, c, w, responses[active]*np.sqrt(value))
        rows['opposite_statistic'] = float(np.sum(difference**2/(4*g2*var_p*quiet)))
        rows['gain_statistic'] = float(np.sum(difference**2/(var_p*quiet)))
        controls[name] = rows
    return dict(signs=len(d), score=measured, difference_chi2=float(difference@difference/6),
                zero_paths=int(sum(np.linalg.norm(responses[active], axis=1)<1.e-11)),
                predictions=controls)


def combine(rows):
    n = 8*len(rows)
    measured = sum(row['score'] for row in rows)
    summary = {}
    for name in paired.RATES:
        models = [r['predictions'][name] for r in rows]
        summary[name] = scores = {}
        for label in ('given','one_side','one_after_meter','paired'):
            mu = sum(r[label]['mean'] for r in models)
            variance = sum(r[label]['variance'] for r in models)
            delta = max(0., measured-mu)
            scores[label] = dict(mean=mu, variance=variance, cantelli=variance/(variance+delta**2))
        q = sum(m['opposite_statistic'] for m in models)
        scores['opposite_statistic'] = q
        scores['opposite_tail'] = float(chi2.cdf(q,n))
        scores['gain_gap_upper'] = sqrt(sum(m['gain_statistic'] for m in models)/chi2.ppf(.025,n))
    base = sum(row['difference_chi2'] for row in rows)
    return dict(score=measured, signs=sum(r['signs'] for r in rows), difference_chi2=base,
                dof=n, equal_upper_tail=float(chi2.sf(base, n)), predictions=summary)


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    data = {key:trial(key, row) for key,row in manifest.items()}
    return dict(panels=data, groups={level or 'all': combine([r for k,r in data.items()
                if k.startswith(level)]) for level in ('L1','L2','')})


if __name__ == '__main__':
    data = report()
    (HERE/'contact.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    for level, row in data['groups'].items():
        print(level, row['signs'], row['score'], row['difference_chi2'],
              row['predictions']['F30'])
