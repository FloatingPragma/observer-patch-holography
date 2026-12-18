"""How small can the report noise be for a fixed calibrated mode response?"""
import json
from math import asin, ceil, exp, lgamma, log, pi, sqrt, tanh

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

from . import spacing, thermal
from .clock import HERE
from ..unison import candidate
from ..unison_loom import quantum_surface as field, surface


def volume(rows, level='L2'):
    """Maximum probability of the observed residual ball for a covariant joint read."""
    bands = [b for name, p in rows.items() if name.startswith(level) for b in p['bands']]
    size = sum(b['modes'] for b in bands)
    radius_sq = sum(b['projected'] for b in bands)
    # In quiet coordinates the canonical pair has commutator 2 i action.
    upper = size*log(1.5*radius_sq)-lgamma(size+1)
    return dict(modes=size, radius_sq=radius_sq, primitive_probability=min(1., exp(upper)),
                minimum_power=ceil(exp((log(thermal.TAIL)-upper)/size)))


def threshold(t, k, alpha, u):
    """Inverse largest allowed action, in units of determinant powers."""
    response, _ = field.response(t, k, alpha)
    a, b = np.linalg.eigvalsh(np.linalg.inv(response.T@response))
    theta = 2*asin(k*field.H/2)
    c = 1/tanh(theta/(2*u)) if u else 1.
    # det(diag(a,b) - action*c I) >= action^2, both entries positive.
    return float((c*(a+b)+sqrt(c*c*(a-b)**2+4*a*b))/(12*a*b))


def balance_sheet(key, row):
    """Cancel arbitrary magnetic drives with the measured loop channel."""
    info, tape, _, receipts = spacing.receive(HERE/'records'/key)
    if receipts != row['receipts']:
        raise ValueError('unmatched deliveries')
    basis = surface.frame(info)
    observations = surface.forcing(info, tape, basis)
    d = dict(**basis, **observations, y=tape['close']@basis['P'],
             o=((tape['lo']+tape['hi'])/2)@basis['P'])
    bands = []
    for band in thermal.BANDS:
        k = float(d['k'][band][0])
        b = field.constant_test(d, band)
        bands.append(dict(**b, theta=2*asin(k*field.H/2)))
    return bands


def balance_limit(rows, level):
    bands = [b for key, entries in rows.items() if key.startswith(level) for b in entries]
    n = sum(b['dof'] for b in bands)
    cut = chi2.ppf(thermal.TAIL, n)
    ratio = sum(3*b['theta']*b['measured']/b['v1'] for b in bands)/cut
    result = {}
    for u, name in ((thermal.NOMINAL, 'ordinary'), (2*pi/log(3), 'one_turn')):
        value = sum(6*b['measured']*tanh(b['theta']/(2*u))/b['v1'] for b in bands)
        result[name] = dict(primitive_statistic=value, lower_tail=float(chi2.cdf(value, n)),
                            minimum_power=ceil(cut/value))
    return dict(dof=n, cutoff=float(cut), linear_u_per_power=float(ratio), **result)


def silence(key):
    """Find an active boundary with nonadjacent vacancies and doubles.

    The inserted pass is a mathematical control. Its ledger is not part of
    the measured record. The original suffix still settles the loads.
    """
    info, tape, _, _ = spacing.receive(HERE/'records'/key)
    partners, edges, order, _, _ = candidate.appointments(info)
    i, j = np.asarray(edges).T
    words = spacing.sphere._codes(info).reshape(len(partners), -1, 3).astype(int)
    for k in range(1, info['passes']):
        start = words[:, k-1, 2]//3 % 3
        if not (0 in start and 2 in start) or np.any(abs(start[i]-start[j]) == 2):
            continue
        choose = (start[i] > start[j]).astype(int)
        for reverse in [False, True]:
            loads = start.copy()
            layers = spacing.sphere._layers(edges, partners, reverse)
            frozen = spacing.sphere._pass(loads, layers, choose).astype(int)
            if (not np.array_equal(loads, start) or
                    np.any(frozen//27 != frozen//3 % 3)):
                raise ValueError('invalid static passage')
            for t in range(k, info['passes']):
                bits = (tape['lo'][t] > tape['hi'][t]).astype(int)
                actual = spacing.sphere._pass(loads, layers, bits[order])
                if not np.array_equal(actual, words[:, t]):
                    raise ValueError('different suffix')
            if 0 in loads and 2 in loads:
                raise ValueError('failed to stop')
        return dict(after_write=k, vacancies=int(sum(start == 0)), doubles=int(sum(start == 2)),
                    bits_required=int(sum(start[i] != start[j])))
    return None


def check_layout(key, horizon, umin):
    info = spacing.receive(HERE/'records'/key)[0]
    b = surface.frame(info)
    records = []
    for band in thermal.BANDS:
        k = float(b['k'][band][0])
        alpha = float(b['alpha'][band][0])
        def limit(t, u):
            return threshold(t, k, alpha, u)
        def ceiling(q):
            theta = 2*asin(k*field.H/2)
            if q < limit(horizon, 0):
                return None
            return float(brentq(lambda u: limit(horizon, u)-q, 0., 4*q*theta))
        bound = limit(horizon, thermal.NOMINAL)
        early = limit(thermal.STOP, thermal.NOMINAL)
        # The covariance constraint is monotone under extending the horizon.
        q = ceil(bound)
        t = horizon+1
        while limit(t, thermal.NOMINAL) <= q:
            t += 1
        records.append(dict(k=k, alpha=alpha, horizon=horizon, vacuum=limit(horizon, 0),
                            first_write=limit(1, thermal.NOMINAL), early=early, ordinary=bound,
                            sign_lower=limit(horizon, umin), one_turn=limit(horizon, 2*pi/log(3)),
                            next_failure=t, q=q, max_u=ceiling(q)))
    return records


def report():
    first = json.loads((HERE/'thermal.json').read_bytes())
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    balance = {key: balance_sheet(key, entry) for key, entry in manifest.items()}
    levels = {}
    for prefix in ('L1', 'L2'):
        exemplar = max((k for k in manifest if k.startswith(prefix)), key=lambda k: manifest[k]['writes'])
        bands = check_layout(exemplar, manifest[exemplar]['writes'], first['ordinary_u'][0])
        levels[prefix] = dict(bands=bands, volume=volume(first['panels'], prefix),
                              balanced=balance_limit(balance, prefix), repeat=silence(exemplar))
    return dict(levels=levels, balanced=balance)


if __name__ == '__main__':
    data = report()
    (HERE/'joint_meter.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    for name, entry in data['levels'].items():
        print(name, entry)
