"""Angular controls for the first two complete multiplets of the field reader."""
import json

import numpy as np
from scipy.stats import f

from ..unison_dwell.read import receive
from .surface import frame, S
from .law import HERE, BOOKINGS


def readings(key):
    info,tape,_,receipts = receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError("wrong delivery")
    z = np.sqrt(S)*(tape['lo']-tape['hi'])/2
    return z@frame(info)['P']


def powers(x):
    return np.column_stack([np.sum(x[:,:3]**2,axis=1),np.sum(x[:,3:]**2,axis=1)])


def wick(phi):
    """Unit local variance in this chart."""
    return np.sqrt(2)*(phi**2-1),4*np.pi/np.sqrt(3)*(phi**4-6*phi**2+3)


def analytic_dot(mu):
    return (3*mu+5*(3*mu**2-1)/2)/8


def analysis(x,first):
    a,b = powers(x).T
    r = 3/5
    log_lr = float(np.sum(2.5*np.log(r)+4*np.log((a+b/r)/(a+b))))
    out = dict(n=len(x),energy=[float(a.sum()),float(b.sum())],
               ratio=float(b.sum()/5/(a.sum()/3)),
               direction_nats_over_fresh_chord=log_lr)
    if first:
        df = (5*len(x),3*len(x))
        out['central95_ratio'] = (out['ratio']/f.ppf([.975,.025],*df)).tolist()
        out['upper_tail_chord'] = float(f.sf(out['ratio']/r,*df))
    # One fixed pair of continuous angular evaluation points.
    from .surface import harmonics
    pair = harmonics(np.array([[0,0,1],[1,0,0]]))
    field = x@pair.T/np.sqrt(8)
    A,B = wick(field)
    out['right_angle_products'] = [float(np.mean(u[:,0]*v[:,1])) for u,v in
                                   [(field,field),(A,A),(B,B),(A,B)]]
    return out


def run():
    data = {f'L{l}-{s}':readings(f'L{l}-{s}') for l,s in BOOKINGS}
    result = dict(first_coordinates={k:v[0].tolist() for k,v in data.items()})
    for key,level in [('all',''),('L1','L1'),('L2','L2')]:
        seq = [v for k,v in data.items() if k.startswith(level)]
        result[key] = dict(opening=analysis(np.stack([d[0] for d in seq]),True),
                           fresh=analysis(np.vstack(seq),False))
    return result


if __name__=='__main__':
    out = run()
    (HERE/'channels.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(out['all'])
