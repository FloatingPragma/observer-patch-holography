"""Exact first multiplet on the two received layouts, without a round chart."""
from fractions import Fraction
import json

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ..unison_dwell.read import receive
from .law import BOOKINGS, HERE
from .sweep import oriented


def inertia(B):
    """Rational symmetric elimination by congruence, no tolerance."""
    size = len(B)
    rows = [{j:Fraction(int(B[i,j])) for j in range(i,size) if B[i,j]} for i in range(size)]
    signs = []
    for i,row in enumerate(rows):
        pivot = row.pop(i,0)
        if not pivot:
            raise ArithmeticError('need different pivot')
        signs.append('+' if pivot>0 else '-')
        for j,a in row.items():
            scale = a/pivot
            for k,b in row.items():
                if k>=j:
                    rows[j][k] = rows[j].get(k,0)-scale*b
    return ''.join(signs)


def shells(K):
    deg = np.diag(K)
    roots = np.flatnonzero(deg==5)
    adj = np.diag(deg)-K
    if not np.isin(adj,[0,1]).all() or not np.array_equal(adj,adj.T) or np.any(K.sum(axis=0)):
        raise ValueError('not a simple graph Laplacian')
    dist = shortest_path(adj,unweighted=True,directed=False)
    if not np.isfinite(dist).all():
        raise ValueError('disconnected corner graph')
    hops = dist[np.ix_(roots,roots)]
    if len(roots)!=12 or not np.isin(deg,[5,6]).all():
        raise ValueError('not a triangular refinement')
    split = int(hops[hops>0].min())
    A = (hops==split).astype(int)
    D = shortest_path(A,unweighted=True,directed=False)
    if not np.array_equal(np.sort(D,axis=1),np.tile(np.repeat(np.arange(4),[1,5,5,1]),(12,1))):
        raise ValueError('wrong root distances')
    if not np.array_equal(A@A,5*np.eye(12)+2*A+2*(D==2)):
        raise ValueError('wrong corner graph')
    if not np.array_equal(A@(D==3),D==2):
        raise ValueError('opposite map mismatch')
    return roots,D,split


def four(X,D):
    values = []
    for j in range(4):
        batch = X[D==j]
        if not np.all(batch==batch[0]):
            raise ArithmeticError('root compression depends on more than distance')
        values.append(int(batch[0]))
    return values


def positive(a,b):
    """a + b sqrt(5) > 0."""
    if a>=0:
        return b>0 or a*a>5*b*b
    return b>0 and 5*b*b>a*a


def certificate(K):
    roots,D,n = shells(K)
    d = np.diag(K)
    size = len(K)
    shift = 6*n*n*K-7*np.diag(d)
    pivots = inertia(shift)
    if pivots.count('-')!=4:
        raise ArithmeticError('not four low eigenvalues including constant')
    # T = 60 I - 5 M^{-1} K. Work in arbitrary precision integers.
    adj = np.diag(d)-K
    neighbours = [np.flatnonzero(a) for a in adj]
    if (30 % d).any():
        raise ValueError('unexpected valence')
    def step(X):
        return 30*X+(30//d)[:,None]*np.array([X[t].sum(axis=0) for t in neighbours])
    R = np.eye(size,dtype=object)[:,roots]
    witness = None
    for i in range(size):
        four(R[roots],D)
        if witness is None:
            a,b,c,e = four(-R.T@shift.astype(object)@R,D)
            if positive(a-e,b-c):
                witness = dict(power=i,constant=str(a-e),radical=str(b-c))
        R = step(R)
    if not witness:
        raise ArithmeticError('slow projector not located')
    return dict(size=size,subdivision=n,pivots=pivots,powers_checked=size,
                threshold=[7,n*n],witness=witness)


def gram(D, fast=False):
    s = (-1 if fast else 1)/np.sqrt(5)
    return np.array([1.,s,-s,-1.])[D.astype(int)]


def run():
    result = {}
    for level in (1,2):
        ks = []
        for l,seed in BOOKINGS:
            if l!=level:
                continue
            key = f'L{l}-{seed}'
            info,_,_,receipts = receive(HERE/'records'/key)
            if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
                raise ValueError('wrong delivery')
            C,_ = oriented(info)
            ks.append(C.T@C)
        if not all(np.array_equal(ks[0],m) for m in ks):
            raise ValueError('unmatched mesh')
        result[f'L{level}'] = certificate(ks[0])
    return result


if __name__=='__main__':
    data=run()
    (HERE/'slow_band.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print(data)
