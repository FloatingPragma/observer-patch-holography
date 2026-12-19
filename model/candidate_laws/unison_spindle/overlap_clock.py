"""Can the recorded free hand measure a change in electrical distinguishability?"""
import json

import numpy as np
from scipy.special import rel_entr

from ..chime import ports, sphere
from ..unison_loom import balance, reader
from . import clock, spacing
from .clock import HERE, LOW, RHO, STOP


def periods(power):
    """Compare opposite mixtures within a write, and separately the endpoints."""
    u,w = np.polynomial.legendre.leggauss(32)
    s = (1+u)/2
    factor = s*s/(1+s*s)/24
    def average(g):
        return np.exp(-power[:,:,None]*g*factor)@(w/2)
    rates = dict(fixed=np.ones_like(power),stopped=np.zeros_like(power),
                 integrated=average(1.),endpoint=np.exp(-power/48),
                 integrated10=average(10.),endpoint10=np.exp(-10*power/48))
    for label in ('integrated','endpoint','integrated10','endpoint10'):
        rates['mean_'+label] = np.full_like(power,rates[label].mean())
        rates['unit_'+label] = rates[label]/rates[label].mean()
    return rates


def prepare(info,contrast,*,stop=None):
    mesh = reader.layout(info)
    n = mesh.n
    length = min(info['passes'],STOP if stop is None else stop)
    codes = sphere._codes(info).reshape(n,-1,3)[:,:length].astype(int)
    mask = (codes//27!=codes//3%3).any(axis=2).T
    if contrast.shape!=(length,len(mesh.pair)):
        raise ValueError('incomplete settings')
    tape = dict(lo=contrast/2,hi=-contrast/2)
    first = reader.replay(info,tape,mask,report=True,stop=length)
    electric = first['electric']
    change = np.diff(electric,axis=0,prepend=np.zeros_like(electric[:1]))
    D = balance.design(info)[0]
    power = change**2@abs(D).T
    left = codes[mesh.pair[:,0],:,mesh.slot[:,0]].T
    move = (left//27!=left//3%3)&((left//27+left//9%3)%2==1)
    return mesh,mask,first['U'],move,power


def predicted(info,contrast):
    mesh,mask,links,move,power = prepare(info,contrast)
    rates = periods(power)
    durations = np.stack(list(rates.values()))
    p = propagate(mesh,mask,links,move,contrast,LOW*durations,LOW*durations*RHO)
    return mask,rates,dict(zip(rates,p,strict=True))


def propagate(mesh,mask,links,move,contrast,low,high):
    """Rotate the two components at separately specified local angles."""
    hand = np.tile(reader.RESET,(len(low),mesh.n,1))
    out = []
    for t,active in enumerate(mask):
        angle = low[:,t,:,None]
        initial = hand[:,:,:3]
        fixed = initial@clock.AXIS
        hand[:,:,:3] = fixed+np.exp(-1j*angle)*(initial-fixed)
        hand[:,:,3:] *= np.exp(-1j*high[:,t,:,None])
        turn = reader.pulses(ports.H[mesh.port],contrast[t]/np.sqrt(12))
        for edges in mesh.visits:
            i,j = mesh.pair[edges].T
            a = turn[edges]@hand[:,i,:,None]
            b = reader.adjoint(turn[edges])@hand[:,j,:,None]
            swap = move[t,edges,None,None]
            link = links[t,edges]
            hand[:,i] = np.where(swap,reader.adjoint(link)@b,a)[...,0]
            hand[:,j] = np.where(swap,link@a,b)[...,0]
        end = np.flatnonzero(active)
        amp = hand[:,end,0]+np.where(end%2,-1j,1)*hand[:,end,3]
        out.append(abs(amp)**2/2)
        hand[:,end] = reader.RESET
    p = np.concatenate(out,axis=1)
    if not np.isfinite(p).all() or np.max(p)>1+1.e-8:
        raise ArithmeticError('invalid response')
    return np.minimum(p,1.)


def evaluate(fixed,p,plus):
    q0 = np.where(plus,fixed,1-fixed)
    q = np.where(plus,p,1-p)
    if min(q.min(),q0.min())<=0:
        raise ArithmeticError('zero sign probability')
    gain = float(np.log(q0/q).sum())
    expected = float((rel_entr(fixed,p)+rel_entr(1-fixed,1-p)).sum())
    log_affinity = np.log(np.sqrt(p*fixed)+np.sqrt((1-p)*(1-fixed))).sum()
    return dict(log_gain=gain,expected=expected,log_affinity=float(log_affinity))


def panel(key,expected):
    info,tape,signs,got = spacing.receive(HERE/'records'/key)
    if got!=expected['receipts']:
        raise ValueError('unmatched receipt')
    mask,rates,p = predicted(info,(tape['lo']-tape['hi'])[:STOP])
    if not np.array_equal(signs[:STOP]!=0,mask):
        raise ValueError('unpredicted readings')
    plus = signs[:STOP][mask]>0
    scores = {k:evaluate(p['fixed'],v,plus) for k,v in p.items()}
    duration = {k:dict(minimum=float(v.min()),average=float(v.mean())) for k,v in rates.items()}
    return dict(n=len(plus),periods=duration,scores=scores)


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    panels = {k:panel(k,v) for k,v in book.items()}
    groups = {}
    for name in ('L1','L2','all'):
        runs = [d for k,d in panels.items() if name=='all' or k.startswith(name)]
        groups[name] = dict(n=sum(r['n'] for r in runs),scores={
            k:{field:sum(r['scores'][k][field] for r in runs) for field in vals}
            for k,vals in runs[0]['scores'].items()})
    return dict(panels=panels,groups=groups)


if __name__=='__main__':
    data = report()
    (HERE/'overlap_clock.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for name,r in data['groups'].items():
        print(name,r['n'],{k:round(v['log_gain'],3) for k,v in r['scores'].items()})
    print(data['groups']['all']['scores'])
