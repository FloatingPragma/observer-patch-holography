"""Contact windows and an integer ambiguity in local proper clock rates."""
from fractions import Fraction
import json

import numpy as np

from . import moment_map, reader, seal_clock as sc


def table(mesh):
    target = np.zeros((mesh.n,3),int)
    diff = np.zeros_like(target)
    for side in [0,1]:
        i,j = mesh.pair[:,side], mesh.pair[:,1-side]
        x,y = mesh.slot[:,side], mesh.slot[:,1-side]
        target[i,x],diff[i,x] = j,y-x
    return target,diff


def fit(peer,limits):
    """Solve k[i]-k[peer] <= limits by relaxing all three bounds at once."""
    k = np.zeros(len(peer),dtype=int)
    for _ in range(len(peer)):
        new = np.minimum(k,(k[peer]+limits).min(axis=1))
        if np.array_equal(k,new):
            return k-k.min()
        k = new
    return None


def witness(peer,limits):
    n = len(peer)
    ids = np.arange(n)
    values = np.zeros(n,dtype=int)
    prev = np.zeros(n,dtype=int)
    for _ in range(n):
        choice = values[peer]+limits
        best = np.argmin(choice,axis=1)
        drop = choice[ids,best]<values
        prev[drop] = peer[ids,best][drop]
        values[drop] = choice[ids,best][drop]
    i = int(np.flatnonzero(drop)[0])
    tour = []
    while i not in tour:
        tour.append(i)
        i = int(prev[i])
    path = tour[tour.index(i):]
    order = np.array(path)
    cols = np.argmax(peer[order]==np.roll(order,-1)[:,None],axis=1)
    if limits[order,cols].sum()>=0:
        raise ValueError('uncertified negative cycle')
    return path


def overlap(peer,diff):
    # Offsets expressed in slot units. The worst mismatch is a cycle mean
    # with denominator at most n. Search then verify both inequalities.
    step = 4*len(peer)**2
    left,right = -1,step
    if fit(peer,step*(1+diff)) is None:
        raise ValueError('no common windows')
    while right-left>1:
        mid = (left+right)//2
        if fit(peer,mid+step*diff) is None:
            left = mid
        else:
            right = mid
    mu = Fraction(right,step).limit_denominator(len(peer))
    a,b = mu.numerator,mu.denominator
    k = fit(peer,a+b*diff)
    cycle = witness(peer,left+step*diff)
    delta = [int(diff[i,peer[i]==j].item())
             for i,j in zip(cycle,cycle[1:]+cycle[:1],strict=True)]
    if k is None or sum(delta)*b!=-a*len(cycle):
        raise ValueError('unmatched primal and cycle')
    return dict(mu=[a,b],slots=k.tolist(),cycle=cycle,diff=delta)


def limits(diff,n,units):
    # Unit lambda is one full clock revolution in active periods.
    # The two contact windows must overlap for the specified revolution count.
    return ((1+diff)*(12*n+1))//36-units


def itinerary(mesh,k,n,units):
    lam = 12/(12*n+1)
    t = k[mesh.pair]*lam+mesh.slot/3
    start = t.max(axis=1)
    end = t.min(axis=1)+1/3
    if np.min(end-start)<units*lam-1.e-12:
        raise ArithmeticError('short window')
    return start, end


def proper(h,departure,dist,tau):
    """Maximum proper duration between comoving addresses, c=1."""
    if not h:
        return np.sqrt(np.maximum(0.,tau*tau-dist**2))
    # De Sitter timelike geodesic in the flat chart.
    z = np.sinh(h*tau/2)**2-(h*dist/2)**2*np.exp(h*(2*departure+tau))
    return 2*np.arcsinh(np.sqrt(np.maximum(z,0.)))/abs(h)


def charts(info,delay,mesh,k,n,units):
    start,end = itinerary(mesh,k,n,units)
    lam = 12/(12*n+1)
    rank = info['level']
    T = info['passes']
    radius = (7 if rank==2 else 4)*lam
    pos = radius*moment_map.bearings(info)
    a,b = mesh.pair.T
    dist = np.linalg.norm(pos[a]-pos[b],axis=1)
    first = np.arange(T)[:,None]+start+(units-2)*lam
    last = T+delay.max()+k.max()*lam
    gap = 1-abs(k[a]-k[b])*lam
    # Bound every crossing including those used only to send commitments.
    if dist.min()<=lam or np.exp(.001*last)*dist.max()>=np.sqrt(3)*lam:
        raise ArithmeticError('inspect the free path bracket')
    out = []
    for h in (0.,.001):
        lower,upper = np.full(first.shape,lam),np.full(first.shape,2*lam)
        for _ in range(45):
            mid = (lower+upper)/2
            ready = proper(h,first,dist,mid)>=mid-lam
            lower,upper = np.where(ready,lower,mid),np.where(ready,mid,upper)
        tau = upper
        u = proper(h,first,dist,tau)
        light = (-np.log1p(-h*dist*np.exp(h*first))/h if h else dist)
        if np.any(tau<=light) or np.max(abs(tau-u-lam))>1.e-11:
            raise ArithmeticError('failed proper clock')
        spare = gap-dist*np.exp(h*last)
        if min(spare)<=0:
            raise ArithmeticError('late packet')
        out.append(dict(h=h,packet_slack=float(spare.min()),
                        travel=[float(tau.min()),float(tau.max())],
                        growth=[float(z) for z in [min(tau[-1]/tau[0]),max(tau[-1]/tau[0])]],
                        example=[float(tau[0,0]),float(tau[-1,0])]))
    return dict(radius=radius,latest=float(last),slot_slack=float(min(end-start)-units*lam),
                chord_units=[float(dist.min()/lam),float(dist.max()*np.exp(.001*last)/lam)],
                first_seam=[int(a[0]),int(b[0])],charts=out)


def smallest(setups,units):
    for n in range(1,160):
        if all(fit(p,limits(d,n,units)) is not None for *_,p,d in setups.values()):
            return n
    raise ArithmeticError('no fit')


def collect():
    setups = {}
    for key in sc.KEYS:
        info,_,_,delay,_ = sc.delivered(key)
        mesh = reader.layout(info)
        setups[key] = (info,delay,mesh,*table(mesh))
    short = smallest(setups,2)
    n = smallest(setups,4)
    records = {}
    for key,(info,delay,mesh,p,d) in setups.items():
        k = fit(p,limits(d,n,4))
        records[key] = dict(overlap=overlap(p,d),offsets=k.tolist(),
                            **charts(info,delay,mesh,k,n,4))
    return dict(transport_only=short,winding=n,period=12/(12*n+1),records=records)


if __name__=='__main__':
    print(json.dumps(collect(),indent=2,allow_nan=False))
