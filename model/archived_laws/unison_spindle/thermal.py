"""Common modular increment for Spindle signs and two gauge bands.

All forecasts use the delivered settings. Each active packet is counted once.
"""
import json
from math import asin, ceil, log, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

from ..unison_loom import quantum_surface as field, surface, surface_forecast
from . import clock, profile, spacing
from .clock import HERE, LOW, RHO

TAIL = .025
STOP = 24
NOMINAL = LOW/log(3)
BANDS = (slice(3), slice(3, 8))


def band_inputs(info, tape):
    """Separate settings and transaction words from the reports to score."""
    b = surface.frame(info)
    mesh = spacing.reader.layout(info)
    codes = spacing.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    words = codes[mesh.pair[:, 0], :, mesh.slot[:, 0]].T
    gains = words//3 % 3-words//27
    if not np.any(abs(gains) == 1):
        raise ValueError('no unit current')
    contrast = tape['lo']-tape['hi']
    settings = dict(k=b['k'], sgn=b['sgn'], V=b['V'], j=gains@b['P'],
                    x0=(contrast[0]/sqrt(12))@b['P'])
    drive = surface_forecast.drive(info, contrast, settings)
    mean = surface_forecast.oscillator(settings, drive)
    t = min(info['passes'], STOP)
    if len(mean) != 3*t:
        raise ArithmeticError('mismatched active window')
    x = (tape['lo'][:t]+tape['hi'][:t])/2@b['P']
    z = (2*tape['rate'][:t, :, 1]-3*tape['rate'][:t, :, 3])/5
    g = (z*b['sgn'])@b['V']
    p = tape['close'][:t]@b['P']
    y = np.stack([x, g, p], axis=1).reshape(3*t, 8)
    scale = np.ones_like(y)*sqrt(field.S)
    scale[1::3] /= np.sqrt(b['alpha'])
    return b, (y-mean)*scale


def panel(key, spec):
    info, tape, signs, pair = spacing.receive(HERE/'records'/key)
    if pair != spec['receipts']:
        raise ValueError('unmatched receipts')
    b, r = band_inputs(info, tape)
    home_count = len(info['faces'])
    radius = sqrt(home_count*6*sqrt(3)/(16*pi))
    rows = []
    for band in BANDS:
        k, alpha = float(b['k'][band][0]), float(b['alpha'][band][0])
        u, v = field.response(len(r)//3, k, alpha)
        theta = 2*asin(k*field.H/2)
        left = np.linalg.solve(u.T@u, u.T)
        if not np.allclose(left@u, np.eye(2), rtol=0., atol=1.e-11):
            raise ArithmeticError('missing quadrature')
        proj = left@r[:, band]
        kicks = left@v
        open_p = r[0, band]/sqrt(field.S*field.quiet(k)[1, 1])
        rows.append(dict(k=k, theta=theta, modes=proj.shape[1], opening=float(open_p@open_p),
                         gram=(proj@proj.T).tolist(), meter=(left@left.T).tolist(),
                         kicks=(kicks@kicks.T).tolist(), projected=float(np.sum(proj**2))))
    first, second = (d['theta'] for d in rows)
    # A positive-energy angular Klein-Gordon parent must preserve the
    # sign of its sine in the canonical sampling map. Check the closest lifts.
    def speed(x, y):
        return sqrt((y*y-x*x)/4)*radius
    receipt = pair[0]['active_sha256']
    return dict(active=receipt, homes=home_count, writes=len(r)//3, bands=rows,
                receivers=[d['receiver'] for d in pair],
                speed=speed(first, second), same_turn=speed(first+2*pi, second+2*pi),
                split_turn=speed(first, second+2*pi))


def summarize(results, level, meter=False, opening=False, omit=None):
    rows = [b for key, entry in results.items() if key.startswith(level) and key != omit
            for b in entry['bands']]
    n = sum(b['modes'] for b in rows)*(1 if opening else 2)
    cut = chi2.ppf(TAIL, n)
    weight = np.array([b['opening' if opening else 'projected'] for b in rows])
    theta = np.array([b['theta'] for b in rows])
    gram = np.array([b['gram'] for b in rows])
    noise = np.array([b['meter'] for b in rows])
    kick = np.array([b['kicks'] for b in rows])

    def statistic(u, q=1):
        action = 1/(6*q)
        scale = action/np.tanh(theta/(2*u)) if u else np.full_like(theta, action)
        if not meter:
            return np.sum(weight/scale)
        cov = scale[:, None, None]*np.eye(2)+noise+action**2*kick
        return np.trace(np.linalg.solve(cov, gram), axis1=1, axis2=2).sum()

    def upper(q):
        if statistic(0, q) < cut:
            return None
        return float(brentq(lambda u: statistic(u, q)-cut, 0., 1+q*linear))

    def minimum(u):
        if statistic(u) >= cut:
            return 1
        if meter and np.trace(np.linalg.solve(noise, gram), axis1=1, axis2=2).sum() <= cut:
            return None
        a, b = 1, 2
        while statistic(u, b) < cut:
            a, b = b, b*2
        while b-a > 1:
            m = (a+b)//2
            if statistic(u, m) < cut:
                a = m
            else:
                b = m
        return b

    linear = float(3*theta@weight/cut)
    thresholds = {'vacuum': 0., 'ordinary': NOMINAL, 'one_turn': 2*pi/log(3),
                  'extra_55': (110*pi+LOW)/log(3), 'extra_832040': (1664080*pi+LOW)/log(3)}
    points = {key: dict(statistic=float(statistic(x)), lower_tail=float(chi2.cdf(statistic(x), n)),
                        minimum_power=minimum(x)) for key, x in thresholds.items()}
    return dict(dof=n, cutoff=float(cut), linear_u_per_power=linear,
                results=points, u_ceiling={str(q): upper(q) for q in [1, 2, 3, 4, 6, 10, 20, 50, 100]})


def sign_window(d, turns=0, depth=16):
    """Cover an entire turn with likelihood bounds, allowing a variable low phase."""
    step = (RHO*turns % 1)*2*pi
    limit = clock.score(d, LOW, RHO*LOW)+log(TAIL)
    cells = [pi]
    r = pi
    for i in range(depth+1):
        cells = [x for x in cells if profile.bound(d, x, (x*RHO+step) % (2*pi), RHO*r) >= limit]
        if not cells:
            return None
        if i < depth:
            r *= .5
            cells = [x+offset for x in cells for offset in (-r, r)]
    return [(turns*2*pi+min(cells)-r)/log(3), (turns*2*pi+max(cells)+r)/log(3)]


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    results = {k: panel(k, spec) for k, spec in manifest.items()}
    groups = {}
    for level in ('L2', 'L1'):
        groups[level] = dict(opening=summarize(results, level, opening=True),
                             projected=summarize(results, level), specified=summarize(results, level, meter=True))
    groups['short'] = summarize(results, 'L2', omit='L2-6093')
    d = np.concatenate([clock.observations(key, m['receipts']) for key, m in manifest.items()
                        if key.startswith('L2')])
    interval = sign_window(d)
    return dict(panels=results, groups=groups, signs=len(d), ordinary_u=interval,
                minimum_power=ceil(interval[0]/groups['L2']['projected']['linear_u_per_power']))


if __name__ == '__main__':
    data = report()
    (HERE/'thermal.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    print(data['ordinary_u'])
    for name, group in data['groups']['L2'].items():
        print(name, group)
