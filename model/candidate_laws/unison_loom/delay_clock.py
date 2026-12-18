"""What can one common proper period tell us about conformal arrival times?"""
import json
from math import pi

import numpy as np

from .delay_chart import HERE, WINDOW, table
from .delay_rank import recover


def central(x,g):
    """Inverse conformal time of the mean. Equal clock offsets and gains."""
    a,b = x[...,0],x[...,1]
    if g==0:
        return (a+b)/2
    return -np.logaddexp(-g*a,-g*b)/g+np.log(2)/g


def endpoints(y,opp):
    j = np.flatnonzero(np.arange(len(opp))<opp)
    pairs = np.array([j,opp[j]]).T
    return pairs,np.sort(y[:,pairs],axis=2)


def limit(x,g):
    lo = central(x,g)
    hi = lo.copy()
    missed = x[:,:,1]>WINDOW
    hi[missed] = np.inf
    if g>0:
        one = missed & (x[:,:,0]<=WINDOW)
        hi[one] = x[:,:,0][one]+np.log(2)/g
    delta = np.maximum(lo.max(axis=1)-hi.min(axis=1),0)/2
    return dict(maximum=float(delta.max()),median=float(np.median(delta)),
                over4=int(np.sum(delta>4+1.e-9)),all=delta.tolist())


def clock_free(y,opp,fully_read):
    pairs,x = endpoints(y,opp)
    diff = (x[:,:,None,:]-x[:,None,:,:]).min(axis=-1)
    diff[:,np.arange(6),np.arange(6)] = 0
    remove = (x[:,None,:,1]>WINDOW)
    if fully_read:
        remove = remove|(x[:,:,None,1]>WINDOW)
    diff = np.where(remove,0,diff)
    i,k,j = np.unravel_index(int(diff.argmax()),diff.shape)
    return dict(writes=float(diff[i,k,j]/2),row=int(i),early=pairs[j].tolist(),
                late=pairs[k].tolist(),first=x[i,j].tolist(),last=x[i,k].tolist())


def run():
    records = json.loads((HERE/'delay_readings.json').read_bytes())
    u,v,_ = recover(table(records,'loops')[0][:24])
    opp = np.argmin(u,axis=1)
    rate = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    rates = dict(flat=0.,slow=.0001,growing=.01,shrinking=-.01,turn=rate/(2*pi),
                 modular=2*pi*rate/np.log(3))
    out = dict(rates=rates)
    for name in ['loops','electric']:
        for stat in ['observed','odds','template']:
            y = table(records,name,stat)[0]
            _,x = endpoints(y,opp)
            data = {k:limit(x,g) for k,g in rates.items()}
            data.update(any_clock=clock_free(y,opp,False),resolved=clock_free(y,opp,True))
            out[name+'_'+stat] = data
    return out


if __name__=='__main__':
    data = run()
    (HERE/'delay_clock.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for label,row in data.items():
        if label!='rates':
            print(label,row['resolved']['writes'],np.round([(v['maximum'],v['median']) for k,v in row.items()
                                                           if k in data['rates']],3).tolist())
