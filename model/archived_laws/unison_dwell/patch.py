"""Rate tests in one parent-face chart. Refuse unavailable cones and prefixes."""
from itertools import combinations
from math import pi, sqrt

import numpy as np

from ..chime import memory
from ..unison.round_screen import geometry, law, receive
from . import read

C0 = sqrt(1.5)
PARENT = 1/sqrt(5)
ELL = sqrt(5*sqrt(3)/(4*pi))*sqrt(2-2*PARENT)/sqrt((1+2*PARENT)/3)
CELL = sqrt(3)*ELL**2/2


def no_prefix_bound(n,k):
    """Conservative upper bound on the chance of fewer than k active writes."""
    if k==0:
        return 0.
    return min(1., 2*np.exp(-(10*n*n//22)*(1/7)*(5/7)**3*2.**(-9*k)))


def lattice(faces):
    t = np.asarray(faces)
    n = int(round(sqrt(len(t)/20)))
    c = geometry.chart(t)
    labels,adj = geometry._labels(t,c.edges,n)
    face = next((i,j,k) for i,j,k in combinations(range(12),3)
                if adj[i,j] and adj[j,k] and adj[i,k])
    local = labels[:,face]
    # Sites outside this closed parent have positive weight on some other root.
    on = local.sum(axis=1)==n
    coords = ELL*np.stack([local[:,1]+local[:,2]/2,local[:,2]*sqrt(3)/2],axis=1)
    target = ELL*np.array([n/2,n*sqrt(3)/6])
    centre = int(np.argmin(np.where(on,np.sum((3*local-n)**2,axis=1),np.inf)))
    return c.edges,np.where(on,local.min(axis=1),-1),coords-target,centre


def forcing(edges,flow,q):
    """Use only exogenous gains. The input chart is regular on admitted cones."""
    area = np.full(q, ELL**2)
    def K(x):
        return memory.divergence(memory.differences(x,edges,area),edges,area)
    x,p = np.zeros(q),np.zeros(q)
    output = np.empty((len(flow),q))
    for t,row in enumerate(flow):
        p += memory.divergence(row,edges,area) - law.H/2*K(x)
        output[t] = p
        x += law.H*p
        p -= law.H/2*K(x)
    return output


def sample(folder,r,menu,*,support_radius,centres=None):
    """Menu entries are (time, test). Each test vanishes outside support_radius.

    Centres for the replication statistic require disjoint causal patches.
    """
    if support_radius<=0 or r<1 or not menu or any(time<0 for time,_ in menu):
        raise ValueError("scale or menu")
    log,tape,_,receipts = read.receive(folder)
    if (0 in log['final_loads'] and 2 in log['final_loads']) or tape['rate'][:,:,3].any():
        raise ValueError("not an unlaunched settlement")
    ticks = [int(np.floor(time*r/(C0*law.H))) for time,_ in menu]
    passes = max(ticks)+1
    if passes>log["passes"]:
        return dict(receipts=receipts,available=False,reason='stop')
    edges,margin,X,central = lattice(log['faces'])
    if centres is None:
        centres = [central]
    if len(centres)==0 or any(i<0 or i>=len(X) or margin[i]<0 for i in centres):
        raise ValueError("invalid centre")
    rows = int(np.floor(support_radius*r/(sqrt(3)*ELL/2)))
    if any(margin[i]<passes+rows for i in centres):
        return dict(receipts=receipts,available=False,reason='edge of parent')
    if any(np.linalg.norm(X[i]-X[j])<=2*(support_radius*r+ELL*(4*passes+2))
           for i,j in combinations(centres,2)):
        raise ValueError('overlapping past cones')
    J = receive.loads(log,{k:v for k,v in tape.items() if k!='lab'})
    Y = tape['rate'][:passes,:,1]-forcing(edges,J[:passes],len(X))
    observations = []
    for site in centres:
        x,y = ((X-X[site])/r).T
        values = []
        for k,(_,test) in zip(ticks,menu):
            weights = np.where(margin>=0,np.asarray(test(x,y)),0.)
            if np.any((weights!=0)&(x*x+y*y>support_radius**2+1.e-12)):
                raise ValueError('test violates declared support')
            if np.any((weights!=0)&(margin<k+1)):
                return dict(receipts=receipts,available=False,reason='edge of parent')
            values.append(float((sqrt(CELL)/r)*(weights@Y[k])))
        observations.append(values)
    return dict(receipts=receipts,available=True,writes=[k+1 for k in ticks],
                centres=list(centres),observations=observations)
