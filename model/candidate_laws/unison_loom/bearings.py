"""Constraints on any fixed bearings, then tests of the supplied sky at finite resolution."""
from itertools import combinations
import json
from math import degrees, asin

import numpy as np

from . import surface
from .flight import tracks
from .latency import packet
from .law import BOOKINGS, HERE


def classes(n,paths,step=1):
    """Identify labels proved equal by repeated endpoints on the same ray."""
    labels = np.arange(n)
    change = True
    while change:
        change = False
        for p in paths:
            seq = np.array(p['at'][(-p['start'])%step::step],int)
            if len(seq)<3:
                continue
            for lab in np.unique(labels[seq]):
                ii = np.flatnonzero(labels[seq]==lab)
                if len(ii)<2:
                    continue
                group = np.unique(labels[seq[ii[0]:ii[-1]+1]])
                if len(group)>1:
                    labels[np.isin(labels,group)] = group[0]
                    change = True
    kinds,counts = np.unique(labels,return_counts=True)
    return dict(upper=len(kinds),largest=int(max(counts)),
                first=int(sum(labels==labels[0])),last=int(sum(labels==labels[-1])),
                ties=[np.flatnonzero(labels==k).tolist() for k in kinds if sum(labels==k)>1])


def unit(x):
    return x/np.maximum(1e-15,np.linalg.norm(x,axis=-1,keepdims=True))


def chart(key):
    info = packet(key)[0]
    vertices = surface.chart(info['faces']).xyz[np.array(info['faces'])]
    centre = unit(vertices.sum(axis=1))
    width = np.arccos((vertices*centre[:,None,:]).sum(axis=-1).min())
    return centre,float(np.degrees(width))


def separator(a,b,c):
    """Choose one oriented plane per triple. The reported score uses actual dot products.

    Try the three bisectors and both normals to the triangle through a, -b, c.
    An axis of zero length has score zero and cannot certify an exclusion.
    """
    normal = np.cross(a+b,c+b)
    best = np.zeros(len(a))
    pole = np.zeros_like(a)
    for candidate in (a-b,c-b,a+c,normal,-normal):
        n = unit(candidate)
        score = np.minimum.reduce([np.sum(n*v,axis=1) for v in (a,-b,c)])
        win = score>best
        pole[win] = n[win]
        best[win] = score[win]
    return best,pole


ANGLES = (10,20,30,45,60)


def certificates(paths,sky,step):
    """Never use a bearing for either receiving home. Keep order, including gaps."""
    groups = {str(e):dict(segments=0,breaks=0) for e in ANGLES}
    seen = 0
    best = None
    for number,p in enumerate(paths):
        at = np.array(p['at'])
        ages = np.flatnonzero(((np.arange(len(at))+p['start'])%step==0)&(at!=0)&(at!=len(sky)-1))
        if len(ages)<3:
            continue
        seen += 1
        triples = np.array(list(combinations(ages,3)),dtype=int)
        value,normal = separator(*sky[at[triples.T]])
        i = int(np.argmax(value))
        angle = degrees(asin(min(value[i],1.)))
        if best is None or angle>best['degrees']:
            witness = triples[i]
            best = dict(degrees=angle,plane=normal[i].tolist(),path=number,kind=p['kind'],
                        writes=(p['start']+witness).tolist(),homes=at[witness].tolist())
        idx = np.argsort(triples[:,2],kind='stable')
        for e in ANGLES:
            conflict = idx[value[idx]>np.sin(np.radians(e))+1e-9]
            if len(conflict):
                case = groups[str(e)]
                case['segments'] += 1
                last = -1
                for first,_,end in triples[conflict]:
                    if first>=last:
                        case['breaks'] += 1
                        last = end
    return dict(eligible=seen,bounds=groups,strongest=best)


def distances(n,paths,step=1):
    """Upper bounds in units of twice the per-visit error, closed under triangle.

    For i < j use the minimum bound to any k >= j. Also run backwards.
    A finite entry proves the exact equality at zero error. All arithmetic
    here is small integer arithmetic, including the shortest paths.
    """
    from scipy.sparse.csgraph import floyd_warshall

    missing = 10**6
    dist = np.full((n,n),missing,dtype=int)
    np.fill_diagonal(dist,0)
    seqs = [np.array(p['at'][(-p['start'])%step::step]) for p in paths]
    pairs = {len(a):np.triu_indices(len(a),1) for a in seqs if len(a)>=3}
    while True:
        old = dist.copy()
        for a in seqs:
            if len(a)<3:
                continue
            i,j = pairs[len(a)]
            for seq in (a,a[::-1]):
                base = dist[seq[:,None],seq[None,:]]
                cost = np.minimum.accumulate(base[:,::-1],axis=1)[:,::-1]+1
                np.minimum.at(dist,(seq[i],seq[j]),cost[i,j])
        dist = floyd_warshall(np.minimum(dist,dist.T)).astype(int)
        if np.array_equal(old,dist):
            return dist


def width_limits(n,paths):
    d = distances(n,paths)
    ids = np.flatnonzero(d[np.argmin(d.max(axis=1))]<10**6)
    # If disconnected, describe the largest forced class.
    if len(ids)<n:
        ids = np.flatnonzero(d[np.argmax((d<10**6).sum(axis=1))]<10**6)
    inside = d[np.ix_(ids,ids)]
    return dict(anchor=int(ids[inside.max(axis=1).argmin()]),size=len(ids),
                radius=int(inside.max(axis=1).min()),diameter=int(inside.max()))


def support(key):
    """How many homes must be outside the chosen path and all its neighbours?"""
    from scipy.sparse.csgraph import shortest_path
    peers = np.array(packet(key)[0]['partners'])
    n = len(peers)
    graph = np.zeros((n,n))
    graph[np.arange(n)[:,None],peers] = 1
    if not np.array_equal(graph,graph.T) or not np.all(graph.sum(axis=1)==3):
        raise ValueError('not a reciprocal three-contact layout')
    diameter = int(shortest_path(graph,unweighted=True).max())
    return dict(diameter=diameter,spare=n-4*(diameter+1))


def run():
    result = {}
    for l in [1,2]:
        all_paths = []
        for lev,s in BOOKINGS:
            if lev!=l:
                continue
            key = f'L{l}-{s}'
            sky,width = chart(key)
            paths = tracks(key)
            all_paths.extend(paths)
            result[key] = dict(max_corner_degrees=width,width=width_limits(len(sky),paths),
                               support=support(key))
            for step in (1,2,4):
                result[key][str(step)] = dict(rays=classes(len(sky),paths,step),
                                              angles=certificates(paths,sky,step))
        result[f'L{l}'] = {str(step):classes(len(sky),all_paths,step) for step in (1,2,4)}
        result[f'L{l}']['width'] = width_limits(len(sky),all_paths)
        for kind in (-1,1):
            result[f'L{l}'][f'kind{kind}'] = classes(len(sky),[p for p in all_paths if p['kind']==kind])
    return result


if __name__=='__main__':
    data = run()
    (HERE/'bearings.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for k,row in data.items():
        if len(k)>2:
            a = row['1']['angles']
            print(k, round(row['max_corner_degrees'],3),a['eligible'],a['bounds'],a['strongest'])
        print(k,[[q[z] for z in ('upper','largest','first','last')] for q in
                  (row[str(s)].get('rays',row[str(s)]) for s in (1,2,4))])
