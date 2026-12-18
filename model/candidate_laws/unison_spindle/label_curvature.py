"""A central statistical curvature from a survey with recorded contact labels."""
import json
from itertools import combinations

import numpy as np

from ..chime import ports
from ..unison_loom import balance, reader, ruler
from . import overlap_power, spacing, survey_gate
from .clock import HERE


def metric(y,n,I):
    """Three spatial metrics normalized to agree at y=0."""
    if y@y>=1.:
        raise ValueError('outside chart')
    base = np.eye(3)+np.outer(y,y)/(1-y@y)
    b = n@y
    q = .5*survey_gate.affinity(I,b)
    gradients = -n*(q*(I**2/6)*b/(1+b*b)**2)[:,None]
    g = gradients.mean(0)
    p = q.mean()
    marked = 2*p*base
    labelled = marked+1.5*gradients.T@(gradients/(q*(1-q))[:,None])/len(n)
    erased = marked+1.5*np.outer(g,g)/(p*(1-p))
    return np.stack([marked,labelled,erased])


def half_scalar(n,I,step=.001):
    """At the centre g is the identity and all first derivatives vanish."""
    def finite(h):
        a = np.eye(3)*h
        origin = metric(np.zeros(3),n,I)
        diag = [metric(x,n,I)-2*origin+metric(-x,n,I) for x in a]
        value = np.zeros(3)
        for i,j in combinations(range(3),2):
            mix = (metric(a[i]+a[j],n,I)+metric(-a[i]-a[j],n,I)
                   -metric(a[i]-a[j],n,I)-metric(a[j]-a[i],n,I))/4
            value += mix[:,i,j]-.5*(diag[i][:,j,j]+diag[j][:,i,i])
        return value/h**2
    return (4*finite(step)-finite(2*step))/3


def compare(n,I):
    weight = I**2/6
    source = float(weight.mean())
    A = n.T@(weight[:,None]*n)/len(n)
    correction = .75*(source**2-np.sum(A*A))
    expected = np.array([source,source,source+correction])
    observed = half_scalar(n,I)-3
    err = float(np.max(abs(expected-observed)))
    if err>1.e-7:
        raise ArithmeticError('curvature derivative')
    return dict(power=weight.tolist(),source=source,erased_excess=float(correction),
                finite_difference=observed.tolist(),error=err)


def panel(key,expected):
    info,tape,signs,got = spacing.receive(HERE/'records'/key)
    if got!=expected['receipts']:
        raise ValueError('different records')
    s = ruler.settings(info,tape['lo'][0],tape['hi'][0])
    good,charts = survey_gate.eligible(info,s)
    D,_,J,_,delta,_,_,_,_,B = balance.observations(info,tape,signs)
    peers = np.asarray(info['partners'])
    proof = survey_gate.certificate(charts,D,delta[0],good,s['path'],peers)
    star = proof['example']
    if star is None:
        raise ValueError('no mismatch')
    m = reader.layout(info)
    gate = reader.pulses(ports.H[m.port],(tape['lo'][0]-tape['hi'][0])/np.sqrt(12))
    z,_ = reader.loops_and_gradient(m,gate)
    I = J[0]-B@((2*z[:,1]-3*z[:,3])/5)
    n = overlap_power.angles(info,D)
    if np.max(abs(D@I-delta[0]))>1.e-10:
        raise ArithmeticError('charge comparison')
    values = {}
    for h,edges in zip(star['stars'],star['contacts'],strict=True):
        values[str(h)] = dict(contacts=edges,change=int(delta[0,h]),**compare(n[edges],I[edges]))
    loc = n[np.nonzero(D)[1].reshape(len(D),3)]
    sine2 = float(np.min(1-((loc*np.roll(loc,1,axis=1)).sum(2))**2))
    floor = .75*sine2/(9*18*144)
    if max(v['erased_excess'] for v in values.values())<floor:
        raise ArithmeticError('witness failed')
    return dict(witness=star['stars'][0],floor=floor,homes=values)


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    return {k:panel(k,v) for k,v in book.items()}


if __name__=='__main__':
    out = report()
    (HERE/'label_curvature.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for key,row in out.items():
        a = row['homes'][str(row['witness'])]
        print(key,row['witness'],row['floor'],a['source'],a['erased_excess'],a['error'])
