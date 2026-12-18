"""A paired read with nonzero commutator. Keep all pointer disturbances."""
import json
from math import expm1, sqrt

import numpy as np

from . import paired, spacing, thermal
from .clock import HERE
from ..unison_loom import quantum_surface as field


def reduced(theta, u):
    # Weight exp(-theta/(2u)) on the purifier. Use the small complement directly.
    return -expm1(-theta/u)/6


def public(theta, u):
    value = reduced(theta, u)
    return value, value


def fit(key, spec, scales=public):
    info, tape, _, pair = spacing.receive(HERE/'records'/key)
    if pair != spec['receipts']:
        raise ValueError('unmatched record')
    d, residual = thermal.band_inputs(info, tape)
    results = {}
    for band in thermal.BANDS:
        k, alpha = float(d['k'][band][0]), float(d['alpha'][band][0])
        theta = 2*np.arcsin(k/6)
        opening, kicks = field.response(info['passes'], k, alpha)
        rows = len(residual)
        r = residual[:, band]
        gram = field.budget(info['passes'], k, alpha)
        for name, u in paired.RATES.items():
            action, noise = scales(theta, u)
            block = noise*(opening[:rows] @ opening[:rows].T)
            block += action**2*(kicks[:rows] @ kicks[:rows].T)
            cov = np.eye(rows)+block
            loss = .5*r.shape[1]*np.linalg.slogdet(cov)[1]
            gain = .5*np.sum(r*(block@np.linalg.solve(cov, r)))-loss
            out = results.setdefault(name, dict(gain=0., frobenius2=0., actions=[], noise=[], limits=[]))
            out['gain'] += float(gain)
            a, b, c = gram
            out['frobenius2'] += float(r.shape[1]*(noise**2*a + 2*noise*action**2*b + action**4*c))
            out['actions'].append(action)
            out['noise'].append(noise)
            # An optional remote read of the conjugate combination has the
            # same one-side gain but a very different variance at first opening.
            if scales is public:
                reverse = (2-6*action)/(3*np.tanh(theta/(2*u)))-noise
                out['limits'].append(float(field.quiet(k)[1, 1]*reverse))
    return results


def report(scales=public):
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    winding = json.loads((HERE/'winding.json').read_bytes())
    rows = {key: fit(key, spec, scales) for key, spec in manifest.items()}
    groups = {}
    for prefix in ('L1', 'L2', ''):
        group = groups[prefix or 'all'] = {}
        for rate in paired.RATES:
            items = {key: v[rate] for key, v in rows.items() if key.startswith(prefix)}
            signs = 0 if rate == 'ordinary' else sqrt(sum(
                winding[k]['models'][rate[1:]]['tv_upper']**2 for k in items))
            bound = min(1., sqrt(sum(v['frobenius2'] for v in items.values())/8))
            group[rate] = dict(gain=sum(v['gain'] for v in items.values()),
                               tv_field=bound, tv_signs=signs, tv_total=min(1., bound+signs))
    return dict(groups=groups, panels=rows)


if __name__ == '__main__':
    data = report()
    (HERE/'partner.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    print(data['groups']['all'])
    print(data['panels']['L2-6093'])
