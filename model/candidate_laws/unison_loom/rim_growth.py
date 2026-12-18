"""Distinct charts with identical local hand probabilities and different prompt returns."""
import json
from math import acosh, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import rim_range as rr, return_clock, clock_fit
from .latency import packet
from .remote_trips import HERE, KEYS


def rays(labels,dim):
    # Unit circumradius, with a small address-dependent rotation in one plane.
    shape = np.vstack([np.zeros(dim), np.linalg.cholesky((np.eye(dim)+1)/2)])
    shape -= shape.mean(axis=0)
    u = shape[labels] / np.linalg.norm(shape[0])
    a = 1.e-4*np.arange(len(u))/len(u)
    x,y = u[:,0].copy(),u[:,1].copy()
    u[:,0],u[:,1] = x*np.cos(a)-y*np.sin(a),x*np.sin(a)+y*np.cos(a)
    return u


def delay(s,r0,speed,cosine,curved):
    # Proper time from emission to reception. A common radial history
    # makes the reverse leg the same function evaluated at the later start.
    def lapse(z):
        f = 1-curved*(r0+speed*z)**2
        return sqrt(f+speed**2)/f
    def gap(h):
        a,b = r0+speed*s,r0+speed*(s+h)
        optical = (acosh((1-a*b*cosine)/sqrt((1-a*a)*(1-b*b))) if curved else
                   sqrt((a-b)**2+2*a*b*(1-cosine)))
        return quad(lapse,s,s+h,epsabs=1.e-12)[0]-optical
    return brentq(gap,0.,.075,xtol=1.e-14)


def panel(info,data,dim,theta,base):
    n,T = len(info['neighbors']),info['passes']
    gamma = theta/rr.FACTOR
    labels = np.array(base['colours'])
    u = rays(labels,dim)
    a,b = np.array([(i,j) for i,row in enumerate(info['neighbors']) for j in row]+
                   [(i,j) for i,_,_,j in rr.gate.rows(info['partners'])]).T
    dif = np.linalg.norm(u[:,None,:]-u[None,:,:],axis=2)
    near = dif[a,b].min()
    if dif[np.triu_indices(n,1)].min()<=0:
        raise ValueError('coincident homes')
    r0 = .045*sqrt((8/3)/(2+2/dim))
    r1 = 1.01*r0
    rate = (r1-r0)/(gamma*T)
    f = 1-r1*r1
    smallest = r0*near
    area_radius = smallest*sqrt(1-smallest**2/4)
    # Upper bound for static optical distance at any two times.
    longest = (r1*dif.max()+r1-r0)/f
    if area_radius**2*rr.BITS<1 or longest>=.075 or .075*base['rounds']>=gamma:
        raise ValueError('area or delay budget')
    # A common bound for the final/initial radar ranges of every distinct pair.
    growth = ((r1-rate*gamma)/(r0+rate*gamma)) * f*(f-rate)/sqrt(1+rate*rate)
    if growth<=1:
        raise ValueError('unresolved growth')
    other = min(info['neighbors'][0])
    c = float(u[0]@u[other])
    comparisons = {}
    for curved in (0,1):
        for moving in (0,1):
            ranges = []
            for start in (0.,(T-1)*gamma):
                h = delay(start,r0,rate*moving,c,curved)
                back = delay(start+h,r0,rate*moving,c,curved)
                ranges.append((h+back)/2)
            tag = ('de_sitter' if curved else 'flat')+('_growing' if moving else '_fixed')
            comparisons[tag] = ranges
    return dict(versions=T,rounds=base['rounds'],min_radius=area_radius,max_delay=longest,
                initial_radius=r0,slope=rate,min_growth=growth,receiver=other,
                cosine=c,radar=comparisons,signs=len(data),log_score=clock_fit.score(data,theta))


def run():
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    placements = json.loads((HERE/'rim_static.json').read_bytes())['runs']
    doc = {}
    for k in KEYS:
        info,*_ = packet(k)
        data = return_clock.read(k,theta)[0]
        doc[k] = {str(d):panel(info,data,d,theta,placements[k][str(d)+'_all']) for d in (2,3)}
    return dict(gamma=theta/rr.FACTOR,theta=theta,records=doc)


if __name__=='__main__':
    result = run()
    (HERE/'rim_growth.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for key,r in result['records'].items():
        print(key, r['3']['receiver'],r['3']['radar'])
