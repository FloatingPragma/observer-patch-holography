"""Do the measured electric signals need three components in one history?"""
import json

import numpy as np
from scipy.stats import chi2

from ..chime import sphere
from ..unison_dwell.read import receive
from .carrier import spatial
from .law import HERE, BOOKINGS
from .reader import replay, S
from .score import WINDOW
from .sweep import oriented


def templates(info,difference,P):
    words = sphere._codes(info).reshape(len(info['faces']),-1,3)
    mask = (words//27!=words//3%3).any(axis=2).T
    pred = replay(info,dict(lo=difference/2,hi=-difference/2),mask,stop=WINDOW)
    return pred['electric'][:min(len(mask)-1,WINDOW)]@P


def low_rank(Z,X,center):
    if center:
        X = X-X.mean(axis=0)
    U,d,_ = np.linalg.svd(X,full_matrices=False)
    T = U[:,d>1e-10]
    A = T.T@Z
    return A.T@A,len(T.T)


def bound(value,n,df):
    return dict(n=int(n),test=float(value),upper=float(chi2.sf(value,n)) if n else None,
                df=int(df),regression_bound=float(chi2.sf(value,df)) if df else None)


def score(item):
    A,n = item
    return bound(max(0.,np.linalg.eigvalsh(A)[0]) if n>2 else 0.,n,max(n-2,0))


def trial(key):
    info,tape,_,receipts = receive(HERE/'records'/key)
    if receipts!=json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong receipt')
    _,P,_,_ = spatial(oriented(info)[0])
    X = templates(info,tape['lo']-tape['hi'],P)
    c = tape['close'][:-1]@P
    o = ((tape['lo'][1:]+tape['hi'][1:])/2)@P
    blocks = np.eye((len(c)+7)//8)[np.arange(len(c))//8]
    result = {}
    for label,Y in [('forecast',X),('blocks',blocks)]:
        for name,z in [('signal',c+o),('noise',c-o)]:
            for offset in [False,True]:
                key = label+'_'+name+('_affine' if offset else '')
                result[key] = low_rank(z[:len(Y)]*np.sqrt(S/2),Y,offset)
    return result


def run():
    by = {f'L{l}-{s}':trial(f'L{l}-{s}') for l,s in BOOKINGS}
    book = json.loads((HERE/'manifest.json').read_bytes())
    omit = max(by,key=lambda k:book[k]['writes'])
    result = dict(omit=omit,individual={k:{x:score(y) for x,y in d.items()} for k,d in by.items()})
    for group,level in [('L1','L1'),('L2','L2'),('shorter','L2')]:
        rows = [d for k,d in by.items() if k.startswith(level) and (group!='shorter' or k!=omit)]
        result[group] = {}
        for name in rows[0]:
            data = [row[name] for row in rows]
            total = sum(y[1] for y in data)
            result[group][name] = dict(common=score((sum(y[0] for y in data),total)),
                separate=bound(sum(score(item)['test'] for item in data),total,
                               sum(max(n-2,0) for _,n in data)))
    return result


if __name__=='__main__':
    out = run()
    (HERE/'plane.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for name in out['L2']:
        print(name,[round(out[k][name]['separate']['upper'],7) for k in ['L1','L2','shorter']])
    for key,r in out['individual'].items():
        print(key,[round(d['upper'],6) if d['upper'] is not None else None
                   for test,d in r.items() if 'signal' in test])
