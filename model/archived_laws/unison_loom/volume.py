"""Compare two families of the statistical ruler. No physical volume data."""
import json

import numpy as np
from scipy.optimize import brentq

from . import aperture, rim
from .law import BOOKINGS, HERE
from .reader import S
from .rim import GAIN, H0, OFFSET, Q0, V0, response, threshold


def ball(v):
    return np.arcsin(np.sqrt(v))-np.sqrt(v*(1-v))


def volume(q, v):
    """In units (C L²)^(3/2)."""
    return 2*np.pi*q**1.5*ball(v)


def matched(q):
    target = volume(Q0, V0)
    return brentq(lambda v: volume(q,v)-target,0.,1.,xtol=1e-15)


def contraction(v):
    return v-1.5*np.sqrt((1-v)/v)*ball(v)


def entropy(p):
    return -p*np.log(p)-(1-p)*np.log((1-p)/4)


def difference(q, fixed):
    v = V0 if fixed else matched(q)
    p = threshold(q,response(v))
    return np.array([volume(q,v),q*v,entropy(p),p*np.log(4)])


def rate(fixed, step=1.e-5):
    # Perturb inner probability, q decreases in the positive direction.
    d = (difference(Q0-step,fixed)-difference(Q0+step,fixed))/(2*step)
    return dict(zip(('volume','qv','S','K'),d.tolist(),strict=True))


def evidence(events):
    """Fit the conditional moment with arbitrary intercept and amplitude."""
    data = events[events[:,7]==1]
    v,y = data[:,8:10].T
    h = response(v)
    var = response(v,2)-h*h
    X = np.column_stack([np.ones_like(v),h-H0])
    cov = np.linalg.inv(X.T@(X/var[:,None]))
    weights = cov@(X.T/var)
    fit = weights@y

    def estimate(direction, shift):
        # A two-sided, finite deviation bound under the declared variance.
        w = np.array(direction)@weights
        se = np.sqrt((w*w)@var)
        a = np.log(2/.05)
        b = np.max(abs(w)*np.maximum(h,1-h))*a/3
        return dict(value=float(w@y+shift), se=float(se),
                    nominal_radius95=float(b+np.sqrt(b*b+2*a*se*se)))

    scale = GAIN*np.log(4)

    def inferred(phi):
        return estimate([scale,-scale*S*H0*(V0-phi)],-scale*OFFSET)

    return dict(admitted=len(v), mean_at_reference=fit[0],
                response_amplitude=estimate([0,1],0), covariance=cov.tolist(),
                inferred_minus_K_rate_matched=inferred(contraction(V0)),
                inferred_minus_K_rate_fixed=inferred(V0),
                fixed_minus_matched=estimate([0,scale*S*H0*(V0-contraction(V0))],0))


def run():
    book = json.loads((HERE/'manifest.json').read_text())
    omit = max(book,key=lambda k:book[k]['writes'])
    out = dict(phi=contraction(V0), matched=rate(False), fixed_radius=rate(True),
               original_D=np.log(2),omit=omit)
    for label,reader in [('restricted',rim),('extended',aperture)]:
        data = {f'L{l}-{s}':reader.sample(f'L{l}-{s}') for l,s in BOOKINGS}
        out[label] = {}
        for name,level in [('L1',1),('L2',2),('shorter',2)]:
            table = np.array([e for k,d in data.items() if k.startswith(f'L{level}-')
                              and (name!='shorter' or k!=omit) for e in d['events']])
            out[label][name] = evidence(table)
            if label=='extended' and name=='L2':
                out[label]['first'] = evidence(table[table[:,0]==1])
    return out


if __name__=='__main__':
    report = run()
    (HERE/'volume.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for k in ('phi','matched','fixed_radius'):
        print(k,report[k])
    for law in ('restricted','extended'):
        for key,d in report[law].items():
            print(law,key,d['admitted'],d['response_amplitude'],d['inferred_minus_K_rate_matched'])
