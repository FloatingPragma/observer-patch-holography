"""Which late transfers could escape detection by the difference of loop phases?"""
import json
from collections import deque
from itertools import pairwise
import numpy as np
from scipy.sparse.csgraph import connected_components, shortest_path

from . import phase_records as pr, product_rank, travel_chart
from .latency import packet
from .law import BOOKINGS, HERE


def orientation(C):
    """Choose a consistent sign around adjacent corners by walking the dual."""
    if not np.isin(C,[-1,0,1]).all() or not np.all(abs(C).sum(1)==2):
        raise ValueError('bad ring incidence')
    s = np.zeros(C.shape[1],int)
    s[0] = 1
    todo = [0]
    while todo:
        f = todo.pop()
        for e in np.flatnonzero(C[:,f]):
            for k in np.flatnonzero(C[e]):
                if not s[k]:
                    s[k] = -C[e,k]*C[e,f]*s[f]
                    todo.append(k)
    if not np.all(s) or (C@s).any():
        raise ValueError('inconsistent orientations')
    return s


def certificate(A,j):
    """Directed heights on the support. A is the coherently oriented incidence."""
    edges = np.flatnonzero(j)
    D = j[edges,None]*A[edges]
    if not (np.all(np.abs(D).sum(1)==2) and np.all(D.sum(1)==0)):
        raise ValueError('need unit directed steps')
    a,b = D.argmin(1),D.argmax(1)
    n = A.shape[1]
    dep = np.bincount(b,minlength=n)
    queue = deque(np.flatnonzero(dep==0))
    out = [[] for _ in range(n)]
    for u,v in zip(a,b,strict=True):
        out[u].append(v)
    H = np.zeros(n,int)
    while queue:
        u = queue.popleft()
        for v in out[u]:
            H[v] = max(H[v],H[u]+1)
            dep[v] -= 1
            if not dep[v]:
                queue.append(v)
    if np.any(dep):
        return None
    if not np.all(D@H>=1):
        raise AssertionError('nonpositive height step')
    return H


def opposite_paths(d):
    """Shortest spatial chain of timed meetings, allowing different labels."""
    G = np.zeros((d.mesh.n,d.mesh.n),int)
    seen = {}
    for e in np.flatnonzero(np.any(d.gains[:-1],axis=0)):
        i,k = d.mesh.pair[e]
        G[i,k] = G[k,i] = 1
        seen[i,k] = seen[k,i] = [int(e),int(np.flatnonzero(d.gains[:-1,e])[0]+1)]
    _,labels = connected_components(G,directed=False)
    sizes = np.bincount(labels)
    row = dict(distinct=len(seen)//2,largest=int(max(sizes)))
    if d.mesh.n==320:
        o = travel_chart.pairing()
        D,P = shortest_path(G,unweighted=True,return_predecessors=True)
        length = D[np.arange(len(o)),o]
        def witness(i):
            if not np.isfinite(length[i]):
                return None
            walk = [int(o[i])]
            while walk[-1]!=i:
                walk.append(int(P[i,walk[-1]]))
            walk.reverse()
            return dict(homes=walk,edge_write=[seen[x] for x in pairwise(walk)])
        row.update(pairs=int(np.isfinite(length).sum()//2),
                   shortest=witness(int(length.argmin())),home=witness(0))
    return row


def audit(key):
    d = pr.read(key)
    j = d.gains[:-1]
    B = packet(key)[-1]
    C = d.C.astype(int)
    s = orientation(C)
    A = C*s
    quiet = np.flatnonzero(~np.any(C[j[0]!=0],axis=0))
    directions = [int(np.flatnonzero(C[:,quiet[0]])[0]),int(np.flatnonzero(C[:,quiet[-1]])[-1])]
    rows = []
    ranks = product_rank.path(j,B,directions=directions,quiet=True)
    for gain,(minor,*_) in zip(j,ranks,strict=True):
        H = certificate(A,gain)
        if H is None:
            raise ValueError((key,'directed cycle'))
        edges = np.flatnonzero(gain)
        G = abs(A[edges]).T@abs(A[edges])
        cycles = len(edges)-len(s)+connected_components(G,directed=False)[0]
        twice = np.bincount(d.mesh.pair[edges].ravel(),minlength=d.mesh.n)>=2
        rows.append(dict(pair=minor['pair'],bits=minor['rank_bits'],transfers=len(edges),
                         cycles=int(cycles),multiple=int(twice.sum()),height=int(max(H))))
    totals = {k:sum(r[k] for r in rows) for k in ('transfers','cycles','multiple')}
    return dict(directions=directions,minimum_bits=min(r['bits'] for r in rows),
                **totals,**opposite_paths(d),steps=rows)


def run():
    results = {}
    for l,s in BOOKINGS:
        k = f'L{l}-{s}'
        row = audit(k)
        results[k] = row
        print(k,len(row['steps']),*(row.get(v) for v in ['transfers','cycles','multiple',
              'minimum_bits','distinct','largest','pairs']),row.get('home',{}).get('homes') if
              row.get('home') else None,flush=True)
    return results


if __name__=='__main__':
    (HERE/'impulse_order.json').write_text(json.dumps(run(),separators=(',',':')).replace('},{','},\n{')+'\n')
