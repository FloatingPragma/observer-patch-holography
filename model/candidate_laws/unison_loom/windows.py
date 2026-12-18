"""Disjoint four-sign comparisons allowing time dependence under the quiet hypothesis."""
import json
import numpy as np
from scipy.special import rel_entr

from ..unison_dwell.read import receive
from .law import HERE, BOOKINGS
from .surface import frame


def groups(key, limit=None):
    info,r,_,receipt = receive(HERE/'records'/key)
    if receipt != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('different deliveries')
    t = (info['passes']-1)//4*4
    if limit is not None:
        if t < limit or limit%4:
            raise ValueError('incomplete window')
        t = limit
    P = frame(info)['P']
    c = r['close'][:t]@P
    o = ((r['lo'][1:t+1]+r['hi'][1:t+1])/2)@P
    return {k:x.T.reshape(-1,4) for k,x in
            dict(closing=c,paired=(c+o)/2,difference=c-o).items()}


def upper(n, agree):
    """Cauchy–Schwarz on positive and negative counts, exponential Markov on their sum."""
    if not 0 <= agree <= n or n<=0:
        raise ValueError('wrong counts')
    q = agree/(2*n)
    if q<=1/16:
        return 1.
    return float(np.exp(-n*(rel_entr(q,1/16)+rel_entr(1-q,15/16))))


def report(x):
    if x.ndim!=2 or x.shape[1]!=4 or not np.isfinite(x).all() or (x==0).any():
        raise ValueError('need four resolved signs')
    pos = (x>0).all(axis=1).sum().item()
    neg = (x<0).all(axis=1).sum().item()
    flip = (np.sign(x)==np.sign(x[:,0:1])*[1,1,1,-1]).all(axis=1).sum().item()
    return dict(n=len(x),positive=pos,negative=neg,agree=pos+neg,
                upper=upper(len(x),pos+neg),flipped=flip)


def run():
    omit = json.loads((HERE/'clock_fit.json').read_bytes())['omit']
    data = {}
    for limit in [24,None]:
        rows = {f'L2-{s}':groups(f'L2-{s}',limit) for l,s in BOOKINGS if l==2}
        for name in ['all','shorter',*rows]:
            subset = [row for key,row in rows.items()
                      if name in ('all',key) or (name=='shorter' and key!=omit)]
            data[f'{limit or "full"}_{name}'] = {
                k:report(np.vstack([r[k] for r in subset])) for k in subset[0]}
    return data


if __name__=='__main__':
    data = run()
    (HERE/'windows.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for name in ['24_all','24_shorter','full_all','full_shorter']:
        print(name,data[name])
