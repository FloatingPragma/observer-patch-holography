"""Test separated signs before attempting an inverse-square calibration."""
import json
import numpy as np
from scipy.stats import binom

from .law import HERE, BOOKINGS
from .surface import frame
from ..unison_dwell.read import receive


def four(key):
    info,r,_,receipt = receive(HERE/'records'/key)
    if receipt != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('different deliveries')
    if info['passes']<5:
        raise ValueError('do not select by stopping time')
    c = r['close'][:4]
    o = (r['lo'][1:5]+r['hi'][1:5])/2
    g = (2*r['rate'][:4,:,1]-3*r['rate'][:4,:,3])/5
    p = frame(info)['P']
    return dict(modes=c@p,edges=c,pairs=(c+o)/2,loops=g,
                noise=r['lo'][:4]-r['hi'][:4])


def check(x):
    if len(x)!=4 or np.any(x==0):
        raise ValueError('need four resolved signs')
    n = x.shape[1]
    same = np.sign(x)==np.sign(x[0])
    count = int(same.all(axis=0).sum())
    gram = x@x.T/n
    return dict(n=n,all_equal=count,upper=float(binom.sf(count-1,n,1/8)),
                last_flipped=int(np.sum(same[:3].all(axis=0)&~same[3])),
                adjacent=int(same[1].sum()),lag2=int(same[2].sum()),
                products=gram.tolist())


def run():
    data = {f'L{l}-{s}':four(f'L{l}-{s}') for l,s in BOOKINGS}
    result = {}
    for name in ['all','L1','L2',*data]:
        rows = [r for key,r in data.items() if name=='all' or key.startswith(name)]
        result[name] = {code:check(np.column_stack([r[code] for r in rows]))
                        for code in rows[0]}
    return result


if __name__=='__main__':
    report = run()
    (HERE/'sky_current.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for code,d in report['all'].items():
        print(code,d['all_equal'],d['n'],d['upper'],d['last_flipped'],
              np.array(d['products'])[0].round(3))
