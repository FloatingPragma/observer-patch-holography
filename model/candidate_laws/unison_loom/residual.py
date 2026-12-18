"""Bound an extra common contribution after the calibrated electric forecast."""
import json
from itertools import combinations
import numpy as np
from scipy.optimize import brentq
from scipy.stats import beta, chi2, ncx2

from ..chime import sphere
from ..unison_dwell.read import receive
from .law import HERE, BOOKINGS
from .reader import S, replay
from .surface import frame
from .windows import report


def residuals(key):
    info,r,_,receipt = receive(HERE/'records'/key)
    if receipt != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('different deliveries')
    if info['passes']<25:
        raise ValueError('incomplete window')
    P = frame(info)['P']
    words = sphere._codes(info).reshape(len(info['faces']),-1,3)
    changed = np.any(words//27 != words//3 % 3,axis=2).T
    contrast = (r['lo'][:24]-r['hi'][:24])/2

    def predict(force):
        tape = dict(lo=contrast,hi=-contrast)
        return replay(info,tape,changed,force=force,stop=24)['electric']@P

    c = r['close'][:24]@P
    o = ((r['lo'][1:25]+r['hi'][1:25])/2)@P
    mean = (c+o)/2
    return {name:(np.sqrt(2*S)*x.T).reshape(-1,4) for name,x in
            dict(active=mean-predict(1.),no_loop=mean-predict(0.),difference=(c-o)/2).items()}


def rms_bound(score,n,alpha=.05):
    """Upper confidence bound in units of one paired detector standard deviation."""
    if chi2.cdf(score,n)<=alpha:
        return 0.

    def gap(lam):
        return ncx2.cdf(score,n,lam)-alpha

    hi = score+n
    while gap(hi)>0:
        hi *= 2
    return float(np.sqrt(brentq(gap,0.,hi)/n))


def audit(x):
    n = x.size
    score = float((x*x).sum())
    table = {}
    gram = x.T@x/len(x)
    for i,j in combinations(range(4),2):
        r = gram[i,j]/np.sqrt(gram[i,i]*gram[j,j])
        tail = beta.sf(r*r,.5,(len(x)-1)/2)
        table[f'{i}{j}'] = dict(product=float(gram[i,j]),cosine=float(r),upper=float(tail))
    return dict(n=n,chi2=score,tail=float(chi2.sf(score,n)),
                upper_rms=rms_bound(score,n),moments=table,signs=report(x))


def run():
    shots = {f'L2-{s}':residuals(f'L2-{s}') for l,s in BOOKINGS if l==2}
    samples = {k:np.vstack([r[k] for r in shots.values()]) for k in next(iter(shots.values()))}
    return dict(scores={k:audit(x) for k,x in samples.items()},
                records={key:x['active'].tolist() for key,x in shots.items()})


if __name__=='__main__':
    data = run()
    (HERE/'residual.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for k,x in data['scores'].items():
        print(k,x['chi2'],x['tail'],x['upper_rms'],x['signs'])
    print(data['scores']['active']['moments'])
