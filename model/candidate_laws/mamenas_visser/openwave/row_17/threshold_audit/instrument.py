"""Actual signed material routing and isotope-tag checks on the pinned six-level law."""
from collections import deque
from functools import cache
from itertools import product

import numpy as np
from scipy.sparse.csgraph import shortest_path

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier


I = np.eye(6)
SWAP = np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
SIGNS = ((np.eye(36)+SWAP)/2,(np.eye(36)-SWAP)/2)
SECOND = law.SECTORS[1]
TAG_COUNT = np.kron(SECOND,I)+np.kron(I,SECOND)
GEN = law.generators(*law.port_vectors())


@cache
def operators(a,b,s):
    setpoint = law.seam_unitary(law.seam_terms(GEN[a],GEN[b]), s)
    return law.pair_kraus(law.kraus(setpoint))


def ports(edge,s):
    return operators(edge[0]%12,edge[1]%12,s)


def levels():
    first = law.seam_unitary(law.seam_terms(GEN[1],GEN[5]),np.sqrt(2))[:3,:3]
    eigen,modes = np.linalg.eig(first)
    order = np.argsort(-np.angle(eigen))
    basis = np.zeros((6,3),complex)
    basis[:3] = modes[:,order]
    phase = eigen[order][0]*np.conj(eigen[order])
    np.testing.assert_allclose(basis.conj().T@basis,np.eye(3),atol=1e-13)
    return basis, phase


def path(board,start,core,forbidden,radius):
    """Breadth-first path to a site at least radius hops from every core stock."""
    distances=shortest_path(board.adjacency(),indices=sorted(core),unweighted=True).min(axis=0)
    prev={start:None}
    q=deque([start])
    while q:
        u=q.popleft()
        if distances[u]>=radius:
            route=[]
            while u is not None:
                route.append(int(u))
                u=prev[u]
            return route[::-1]
        for v in board.neighbours[u]:
            if v not in prev and v not in core and v not in forbidden:
                prev[v]=u
                q.append(v)
    raise ValueError("no available physical path")


def route_tables():
    one,big=carrier.cell(),carrier.federation(2)
    near=path(one,1,{0},set(),3)
    far=path(big,1,{0},set(),5)
    core={6,7,10,11}
    first=path(big,0,core,{1},3)
    second=path(big,1,core,set(first),3)
    assert not set(first)&set(second)
    d=shortest_path(big.adjacency(),indices=first[-1],unweighted=True)
    return near,far,[first,second],int(d[second[-1]])


def selected(edge,basis,fresh=False):
    """Instrument on the two-dimensional first-triplet hot input vs pure ground."""
    cold=basis[:,0]
    V=np.column_stack([np.kron(w,cold) for w in basis[:,1:].T])
    delivered=np.column_stack([np.kron(cold,w) for w in basis[:,1:].T])
    rest=np.kron(np.outer(cold,cold.conj()),basis[:,1:]@basis[:,1:].conj().T)
    pos=[]
    neg=[]
    for i,comp in enumerate(SIGNS):
        # On a negative crossed sign the known cold bb sign is positive;
        # on a positive crossed sign all aa and bb choices clip to zero.
        for K in ports(edge,np.sqrt(2)*i):
            if fresh:
                state=K@V/np.sqrt(2)
            else:
                state=K@comp@V
            (pos if i==0 else neg).append(state)
    passes=[rest@A for A in pos]
    gram=lambda mats:sum(X.conj().T@X for X in mats)
    effects=[gram(neg),gram([A-rest@A for A in pos]),gram(passes)]
    # The real surviving channel on arbitrary spectator entanglement is checked
    # by all logical matrix units, including the off-diagonal pair.
    err=0.
    for j,k in product(range(2),repeat=2):
        actual=sum(np.outer(v[:,j],v[:,k].conj()) for v in passes)
        ideal=np.outer(delivered[:,j],delivered[:,k].conj())/4
        err=max(err,float(np.max(abs(actual-ideal))))
    probs=[float(np.trace(x).real/2) for x in effects]
    for x,p in zip(effects,probs):
        np.testing.assert_allclose(x,p*np.eye(2),atol=2e-14)
    np.testing.assert_allclose(sum(effects),np.eye(2),atol=2e-14)
    return probs,err


def transfer_and_interference(edge,basis,read_colour=False,lower_pair=False):
    """Apply the two-site protocol to the actual anti-correlated spectator pair."""
    c,l,u=basis.T
    hot=basis[:,1:]@basis[:,1:].conj().T
    ray=np.kron(l,np.kron(u,c))+np.kron(u,np.kron(l,c))
    ray/=np.sqrt(2)
    if lower_pair:
        ray=np.kron(l,np.kron(l,c))
    spectral=0.
    detector=np.kron(np.outer(c,c.conj()),hot)
    fullbasis=np.column_stack([np.kron(c,w) for w in (l,u)])
    short=basis[:,1:]
    reduced=np.zeros((4,4),complex)
    for K in ports(edge,0):
        out=(ray.reshape(6,36)@(detector@K@SIGNS[0]).T)
        logical=short.conj().T@out@fullbasis.conj()
        reduced+=np.outer(logical.ravel(),logical.ravel().conj())
        spectral+=np.linalg.norm(out)**2
    np.testing.assert_allclose(np.trace(reduced),spectral,atol=2e-14)
    if read_colour:
        # A deliberately recorded L/U measurement on the travelling stock.
        reduced*=np.equal.outer(np.arange(4)%2,np.arange(4)%2)
    x=np.array([[0.,1.],[1.,0.]])
    parity=(np.eye(4)+np.kron(x,x))/2
    levels=np.array([2,3,3,4])
    energy=[float(sum(reduced.diagonal().real[levels==q])/spectral) for q in (2,3,4)]
    return float(spectral),float(np.trace(parity@reduced).real/spectral),energy


def isotope_controls(board):
    """A count-conserving local operation stays so in any larger material register."""
    labels={(x%12,y%12) for a,b in board.seams for x,y in ((a,b),(b,a))}
    worst=0.
    for a,b in labels:
        for s in (0.,.71,np.sqrt(2)):
            for K in operators(a,b,s):
                for W in SIGNS:
                    op=K@W
                    worst=max(worst,float(np.max(abs(TAG_COUNT@op-op@TAG_COUNT))))
    second=np.eye(6)[:,3]
    first=np.eye(6)[:,0]
    parent_target=first
    daughter_effect=np.kron(SECOND,I-SECOND)
    answer={}
    for case,supply in (("untagged exterior",first),("tagged exterior",second)):
        source=np.kron(parent_target,supply)
        rows=[]
        for j,comp in enumerate(SIGNS):
            entries=[K@comp@source for K in ports((0,1),j*np.sqrt(2))]
            sign=sum(np.vdot(v,v).real for v in entries)
            daughter=sum(np.vdot(v,daughter_effect@v).real for v in entries)
            rows.extend((float(sign-daughter),float(daughter)))
        answer[case]=rows
    assert worst<2e-13
    return answer,worst,len(labels)
