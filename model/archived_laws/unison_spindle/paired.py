"""Compare opposite oscillator clocks on the two recorded angular bands."""
import json
from math import log, pi, sqrt, tanh

import numpy as np
from scipy.stats import chi2

from . import spacing, thermal, winding
from .clock import HERE, LOW

RATES = dict(ordinary=thermal.NOMINAL, **{
    f'F{n}': (LOW+2*pi*winding.fibonacci(n))/log(3) for n in winding.ORDERS})


def scales(theta, u, q=1):
    z = tanh(theta/(4*u))
    return dict(difference=z/(3*q), reverse=1/(3*q*z), independent=(z+1/z)/(6*q))


def result(key, entry):
    info, tape, _, pair = spacing.receive(HERE/'records'/key)
    if pair != entry['receipts']:
        raise ValueError('wrong delivery')
    b, residual = thermal.band_inputs(info, tape)
    # In the same orientation on both copies the second momentum is reflected.
    cases = {}
    for name, u in RATES.items():
        blocks = []
        for index in thermal.BANDS:
            k, alpha = float(b['k'][index][0]), float(b['alpha'][index][0])
            theta = 2*np.arcsin(k/6)
            response, _ = thermal.field.response(info['passes'], k, alpha)
            values = np.linalg.eigvalsh(response.T@response)
            left, singular, _ = np.linalg.svd(response[:len(residual)], full_matrices=False)
            scores = (left.T@residual[:, index])**2
            width = scores.shape[1]
            for model, scale in scales(theta, u).items():
                eigen = singular**2*scale
                gain = .5*(np.sum((eigen/(1+eigen))[:, None]*scores)
                            -width*np.log1p(eigen).sum())
                # Full-length comparison of Gaussian laws. No later mean is required.
                out = cases.setdefault(name+'_'+model, dict(gain=0., frobenius2=0.))
                out['gain'] += float(gain)
                out['frobenius2'] += float(width*scale**2*(values@values))
            z = tanh(theta/(4*u))
            blocks.append(dict(modes=width, theta=float(theta), contrast_variance=z/3,
                               first_eigen=float(min(values)), second_eigen=float(max(values)),
                               exact_max=float(1/max(values))))
        cases[name+'_difference']['blocks'] = blocks
    return dict(cases=cases, n=residual.size, base_chi2=float((residual**2).sum()),
                labels=info['passes'])


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    paths = json.loads((HERE/'winding.json').read_bytes())
    scores = {k: result(k, row) for k, row in manifest.items()}
    groups = {}
    for prefix in ('L1','L2',''):
        keep = {key:d for key, d in scores.items() if key.startswith(prefix)}
        tested = sum(d['n'] for d in keep.values())
        base = sum(d['base_chi2'] for d in keep.values())
        summary = {}
        for rate in RATES:
            metrics = {}
            for variant in ('difference','reverse','independent'):
                panels = [d['cases'][rate+'_'+variant] for d in keep.values()]
                metrics[variant] = sum(r['gain'] for r in panels)
                if variant == 'difference':
                    metrics['tv_field'] = min(1., sqrt(sum(r['frobenius2'] for r in panels)/8))
                    metrics['maximum_ratio'] = max(z['contrast_variance']/z['exact_max']
                                                  for r in panels for z in r['blocks'])
            sign_sq = 0 if rate == 'ordinary' else sum(
                paths[key]['models'][rate[1:]]['tv_upper']**2 for key in keep)
            metrics['tv_total'] = min(1., metrics['tv_field']+sqrt(sign_sq))
            summary[rate] = metrics
        groups[prefix or 'all'] = dict(tested=tested, base=base, base_upper_tail=float(chi2.sf(base, tested)),
                                       full_reports=sum(24*d['labels'] for d in keep.values()), rates=summary)
    return dict(groups=groups, scores=scores)


if __name__ == '__main__':
    data = report()
    (HERE/'paired.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    for name, item in data['groups']['all']['rates'].items():
        print(name, item)
