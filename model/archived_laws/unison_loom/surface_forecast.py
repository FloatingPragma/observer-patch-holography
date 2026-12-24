"""Outcomes withheld from the external drive. Same 24-write limit as reader.py."""
import json

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.stats import chi2

from .law import BOOKINGS, HERE
from .reader import H, S, replay
from .score import WINDOW
from .surface import read
from .quantum_surface import response
from ..chime import sphere
from ..unison_dwell.read import receive


def drive(info, contrast, d):
    """Earlier transaction words, initial contrasts and stated Loom calibration."""
    n = len(info['faces'])
    words = sphere._codes(info).reshape(n,-1,3)
    mask = np.any(words//27 != words//3 % 3,axis=2).T
    forecast = replay(info,dict(lo=contrast/2,hi=-contrast/2),mask,stop=WINDOW)
    z = (2*forecast['loop'][:,:,1]-3*forecast['loop'][:,:,3])/5
    g = (z*d['sgn'])@d['V']
    p = np.cumsum(d['j'][:len(z)]-H*d['k']*g,axis=0)
    x = d['x0']+H*np.vstack([np.zeros_like(p[0]),np.cumsum(p,axis=0)[:-1]])
    return g-d['k']*x


def oscillator(d,magnetization):
    k = d['k']
    x = d['x0'].copy()
    p = np.zeros_like(x)
    out = []
    for i,m in enumerate(magnetization):
        g = k*x+m
        end = p+d['j'][i]-H*k*g
        out.extend([p,g,end])
        x = x+H*end
        p = end
    return np.asarray(out)


def trial(key,small):
    info,tape,_,_ = receive(HERE/'records'/key)
    d = read(key)
    inputs = {k:d[k] for k in ('sgn','V','k','j','x0')}
    m = drive(info,tape['lo']-tape['hi'],inputs)
    t = len(m)
    scale = np.sqrt(S)*np.tile(np.stack([np.ones(8),1/np.sqrt(d['alpha']),np.ones(8)]),(t,1))
    measured = np.stack([d['o'][:t],d['g'][:t],d['y'][:t]],axis=1).reshape(-1,8)
    residual = (measured-oscillator(d,m))*scale
    no_m = (measured-oscillator(d,0*m))*scale
    out = {'zero':[0.,0.],'small':[0.,0.],'unit':[0.,0.],'no_m':[0.,0.]}
    for b in [slice(3),slice(3,8)]:
        k,a = d['k'][b][0],d['alpha'][b][0]
        u,v = response(t,k,a)
        for name,x in [('zero',0.),('small',small),('unit',1.),('no_m',0.)]:
            L = cholesky(np.eye(3*t)+x*(u@u.T)+x*x*(v@v.T),lower=True)
            y = no_m if name=='no_m' else residual
            w = solve_triangular(L,y[:,b],lower=True)
            out[name][0] += float(np.sum(w*w))
            out[name][1] += float(w.shape[1]*np.log(np.diag(L)).sum())
    return dict(t=t,n=measured.size,scores=out)


def run():
    report = json.loads((HERE/'quantum_surface.json').read_bytes())
    small = report['limits']['independent']['kappa']
    book = {f'L{l}-{s}':trial(f'L{l}-{s}',small) for l,s in BOOKINGS}
    out = dict(kappa=small,trials=book)
    for name,level in [('L1','L1'),('L2','L2'),('shorter','L2'),('all','')]:
        group = [d for k,d in book.items() if k.startswith(level)
                 and (name!='shorter' or k!=report['omit'])]
        n = sum(d['n'] for d in group)
        out[name] = dict(n=n)
        base = sum(d['scores']['zero'][0] for d in group)
        for k in group[0]['scores']:
            loss,penalty = np.sum([d['scores'][k] for d in group],axis=0)
            out[name][k] = dict(chi2=loss,tail=float(chi2.sf(loss,n)),
                                 gain=(base-loss)/2-penalty)
    return out


if __name__=='__main__':
    out = run()
    (HERE/'surface_forecast.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for key in ('L2','shorter','all'):
        print(key,out[key])
