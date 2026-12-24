"""Source and probe for one unresolved allocation in an existing Loom journal."""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import linear_sum_assignment

from . import product_replay, phase_choice
from .latency import packet
from .phase_records import HERE, group

END = 60


@dataclass
class Pair:
    label: int
    corner: np.ndarray
    sign: np.ndarray
    delta: np.ndarray
    n: np.ndarray
    height: np.ndarray
    even: np.ndarray
    odd: np.ndarray
    prior: np.ndarray
    reference: np.ndarray
    electric: np.ndarray
    branch: np.ndarray


def references(C):
    # One independent noise comparison per corner, on an incident seam.
    rows,cols = linear_sum_assignment(-abs(C.T))
    if not np.array_equal(rows,np.arange(C.shape[1])) or not np.all(C[cols,rows]):
        raise ValueError('missing reference')
    return cols


def options(d,t,kind):
    m = d.mesh
    # Canonical polarity uses one address. Other signs in the question
    # are given relative to that address. Neither orientation is preferred.
    if kind=='ring':
        switches = abs(d.C.T).astype(bool)
        pivot = switches.argmax(1)
        eligible = np.ones(m.corners,bool)
    elif kind=='single':
        # The first odd incident offer is identified before its own sign.
        work = d.stock[t].copy()
        pivot = np.full(m.corners,-1)
        for stage in m.visits:
            i,j = m.pair[stage].T
            odd = (work[i]+work[j])%2==1
            for e in sorted(stage[odd]):
                pivot[(d.C[e]!=0)&(pivot<0)] = e
            work[i] += d.gains[t,stage].astype(int)
            work[j] -= d.gains[t,stage].astype(int)
        eligible = pivot>=0
        switches = np.arange(len(m.pair))==pivot[:,None]
    else:
        raise ValueError(kind)
    words = np.logical_xor(switches,d.offers[t])
    stock,jalt = phase_choice.allocate(m,d.stock[t],words)
    ok = eligible&(stock.min(1)==0)&(stock.max(1)==2)
    f = np.flatnonzero(ok)
    sign = np.where(d.offers[t,pivot[f]],1,-1)
    delta = ((d.gains[t]-jalt[f])*sign[:,None]).astype(int)
    n = (d.C.T[f]*delta).sum(1).astype(int)
    return f,sign,delta,n


def survey(d,kind='ring',end=END,other=False):
    """Separate inputs for the prediction, taken branch, loop and electric check."""
    info,_,_,j,o,c,z,B = packet(d.key)
    src,_ = product_replay.record(d.key,end)
    predicted = product_replay.predict(src,0.,other=other)
    # Each loop is considered separately. All possible gains enter
    # additively in the electric update and commute during the turn.
    m = len(src.gain)
    C = d.C
    theta0 = src.first@C/2
    angle = theta0 + np.vstack([np.zeros_like(theta0),np.cumsum(predicted[1][:-1]@C,axis=0)])/6
    b = predicted[2][:,:,2]+1j*predicted[2][:,:,3]
    aligned = np.exp(1j*angle)*b/2
    if np.max(abs(aligned.imag))>1.e-7 or np.max(abs(aligned))>1+1.e-7:
        raise ArithmeticError('lost orientation')
    refs = references(C)
    for t in range(1,m-1):
        f,x,D,n = options(d,t,kind)
        if not len(f):
            continue
        # Remove the selected polarity even from the phase. A separate
        # masked replay checks that the prediction needs no taken branch.
        mid = angle[t+1,f]-x*n/12
        val = d.doublet[t+1,f]*np.exp(1j*mid)
        before = d.doublet[t,f]*np.exp(1j*angle[t,f])
        # Opening and closing are independent noisy meters. Use their
        # difference as a fresh blank and their average for the source.
        blank = (o[t+1]-c[t])/np.sqrt(2)
        Jhat = (o[t+1]+c[t]-o[t]-c[t-1])/2+B@z[t]/3
        # Each row has its own midpoint, even if two loops share a seam.
        midj = j[t]-x[:,None]*D/2
        electric = 2*np.sum((Jhat-midj)*C.T[f],axis=1)
        branch = 2*np.sum((Jhat-midj)*D,axis=1)
        yield Pair(t+1,f,x,D,n,aligned[t+1,f].real,val.real,-val.imag,-before.imag,
                   blank[refs[f]],electric,branch)
