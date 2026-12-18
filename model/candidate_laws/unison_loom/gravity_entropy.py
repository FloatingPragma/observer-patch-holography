"""Loom's finite statistical entropy comparison across reference radii.

No new trials. The matched-radius families are calculations, not settled
observations. The separate delivery check reuses the reported apertures.
"""
import json

import numpy as np
from scipy.optimize import brentq

from . import aperture, rim, volume
from .law import BOOKINGS, HERE
from .rim import GAIN, H0, Q0, S, V0, response


# Area = ALPHA*q*v, choosing C*L**2 = 1 as a statistical unit.
ALPHA = 4*np.pi
K = GAIN*H0
ETA = K*S*np.log(4)/ALPHA
RADII = (V0, 1/4, 1/16, 1/64, 1/256)


def probability(w, f, h1, h2=None):
    """On a record pass (F,H,H²). For the conditional law use (q,E H,E H²)."""
    if h2 is None:
        score = h1/response(w) - (1-S*w)
    else:
        score = 4*h1/response(w) - (9/4)*h2/response(w, 2) - (7/4-S*w)
    return .5 + K*(f*score - Q0*S*w)


def matched(q, w):
    """Same statistical volume as the reference (Q0,w)."""
    target = volume.volume(Q0, w)
    return brentq(lambda v: volume.volume(q, v)-target, 0., 1., xtol=1e-15)


def change(q, w):
    """Use the same two moments for every calculation. Positive sign for S+ηA."""
    v = matched(q, w)
    ell = (3*volume.volume(Q0, w)/ALPHA)**(1/3)
    coefficient = ALPHA*ell**4/15
    da = ALPHA*(q*v-Q0*w)
    result = dict(q=q, v=v, ell=ell, area_signal=-da/coefficient,
                  curvature_contrast=3/q-3/Q0,
                  one_limit=-15*S*(q-Q0)**2/(2*q*Q0**2))
    for key, second in [('one', None), ('two', response(v, 2))]:
        p = probability(w, q, response(v), second)
        ds = volume.entropy(p)-volume.entropy(.5)
        result[key] = dict(p=p, ds=ds, residual=(ds+ETA*da)/(ETA*coefficient))
        if key == 'two':
            z = S*(v-w)
            allowance = 4*(p-.5)**2 + np.log(4)*K*q*(2/5)*abs(z)**3
            result[key]['normalized_bound'] = allowance/(ETA*coefficient)
    return result


def slopes(w):
    """Positive variation of 1-q at fixed volume. Hold all reader settings fixed."""
    phi = volume.contraction(w)
    coef = ALPHA*Q0**2*phi/3
    p = rim.threshold(Q0, response(w))
    dp = GAIN*(rim.OFFSET-response(w)+S*response(w)*(w-phi))
    ds = dp*np.log((1-p)/(4*p))
    return dict(w=w, matched_gain=K/response(w), original_p=p,
                original_entropy_slope=ds, matched_entropy_slope=ETA*ALPHA*phi,
                matched_area_slope=-ALPHA*phi, curved_coefficient=coef,
                original_normalized_error=(ds-ETA*ALPHA*phi)/(ETA*coef))


def reports(table):
    """Compare admitted reports to conditional predictions at the realized splits.

    The flag reads F,H,U only. The withheld forecast uses v from the
    setting and load history, before examining these flags.
    """
    f, v, h, u = table[:, 7:11].T
    keep = f == 1
    mean2, var2 = response(v, 2), response(v, 4)-response(v, 2)**2
    second = dict(squared_observed=float((h[keep]**2).sum()),
                  squared_expected=float(mean2[keep].sum()),
                  squared_sd=float(np.sqrt(var2[keep].sum())))
    panels = []
    for w in (V0, 1/16, 1/256):
        out = dict(w=w, admitted_inside=int(np.count_nonzero(keep & (v <= w))))
        for name, two in [('one', False), ('two', True)]:
            threshold = probability(w, f, h, h*h if two else None)
            p = probability(w, f, response(v), mean2 if two else None)
            if np.any((threshold < 0) | (threshold > 1)):
                raise ValueError('invalid flag')
            observed = u < threshold
            fixed = probability(w, f, response(w), response(w, 2) if two else None)
            gain = np.where(observed, np.log(p/fixed), np.log((1-p)/(1-fixed)))
            out[name] = dict(blanks=int(observed.sum()), predicted=float(p.sum()),
                             sd=float(np.sqrt((p*(1-p)).sum())),
                             nats_over_fixed=float(gain.sum()))
        panels.append(out)
    return dict(offers=len(f), admitted=int(keep.sum()), **second, radii=panels)


def audit():
    theory = []
    for w in RADII:
        low, high = [change(q, w) for q in (1/3, 3/4)]
        theory.append(dict(**slopes(w), low=low, high=high,
                           paired_one=low['one']['residual']-high['one']['residual']))
    runs = {f'L{l}-{seed}': aperture.sample(f'L{l}-{seed}') for l, seed in BOOKINGS}
    manifest = json.loads((HERE/'manifest.json').read_text())
    omit = max(runs, key=lambda key: manifest[key]['writes'])
    counts = {key: dict(events=len(d['events']),
                        active_sha256=manifest[key]['receipts'][0]['active_sha256'])
              for key, d in runs.items()}
    panels = {}
    for name, level in [('L1', 1), ('L2', 2), ('shorter', 2)]:
        data = np.array([e for key, d in runs.items() if key.startswith(f'L{level}-')
                         and not (name == 'shorter' and key == omit) for e in d['events']])
        panels[name] = reports(data)
        if name == 'L2':
            panels['L2_opening'] = reports(data[data[:, 0] == 1])
    return dict(statistical_calibration=dict(alpha=ALPHA, eta=ETA, k=K, s=S,
                                              q0=Q0, v0=V0, gain=GAIN),
                calculated=theory, matched_deliveries=counts, omitted=omit,
                observed=panels)


if __name__ == '__main__':
    (HERE/'gravity_entropy.json').write_text(json.dumps(audit(), indent=2, allow_nan=False)+'\n')
