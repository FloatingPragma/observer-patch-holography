"""Do the hands on identified transfers reveal a distant magnitude word?"""
from collections import defaultdict
import json

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.special import logsumexp, ndtr, ndtri

from ..chime import sphere
from ..unison_weave.continuity import endpoints
from . import field_tag, flight, reader
from .law import BOOKINGS, HERE
from .score import WINDOW


def seams(info,B,distributed):
    targets = endpoints(info)[0][0].tolist()
    if distributed:
        for v in np.flatnonzero(np.count_nonzero(B,axis=0)==5):
            e = int(np.flatnonzero(B[:,v])[0])
            if e not in targets:
                targets.append(e)
    return targets


def word(z,targets):
    """Keep all residual bins and extra parities, with three uniform bits missing."""
    u = 2*ndtr(abs(z[targets]))-1
    if np.any(u>=1) or np.any(u<=0):
        raise ValueError('unresolved contrast')
    bits = np.floor(2*u).astype(int)
    answer = int(bits[:3]@[4,2,1])
    w = (np.floor((u-.5*bits)/field_tag.BIN)+.5)*field_tag.BIN
    axes = np.resize([4,2,1,3,5,6,7],len(targets))
    design = np.array([[(int(a)&b).bit_count()%2 for a in axes] for b in range(8)])
    parity = design[answer]^bits
    panel = np.tile(z,(8,1))
    panel[:,targets] = np.sign(z[targets])*ndtri((1+w+.5*(design^parity))/2)
    return panel,answer


def select(info,B,paths,targets):
    """Use one completed transfer, exclude even a direct opening at its origin."""
    slots = endpoints(info)[0]
    n,t = len(slots),info['passes']
    adjacency = (np.abs(B)@np.abs(B.T)>0)
    distance = shortest_path(adjacency,indices=targets,unweighted=True).min(axis=0).astype(int)
    mask = np.zeros(n,bool)
    mask[np.isin(slots,targets).any(axis=1)] = True
    codes = sphere._codes(info).reshape(n,t,3).astype(int)
    swap = ((codes//27+codes//9%3)%2==1)&(codes//27!=codes//3%3)
    count = swap.sum(axis=2)
    take = np.zeros((min(t,WINDOW),n,2),int)
    for path in paths:
        moved = defaultdict(list)
        for w,e,a,b,d in path['contacts']:
            if a!=d and 2<=w<=WINDOW:
                moved[w].append((e,a,b))
        for w,items in moved.items():
            if len(items)!=1:
                continue
            e,a,b = items[0]
            if mask[a] or distance[e]==0:
                continue
            i = w-path['start']
            if path['at'][i-1:i+1]!=[a,b] or take[w-1,b,0]:
                raise ValueError('not a unique sampled transfer')
            take[w-1,b,0] = distance[e]
            if not mask[b] and count[a,w-1]==count[b,w-1]==1:
                take[w-1,a,1] = distance[e]
    return take


def trial(key,distributed=False):
    info,tape,signs,_,_,_,_,B = flight.packet(key)
    targets = seams(info,B,distributed)
    take = select(info,B,flight.tracks(key),targets)
    t = len(take)
    codes = sphere._codes(info).astype(int).reshape(take.shape[1],-1,3)
    mask = ((codes//27)!=(codes//3%3)).any(axis=2).T
    z = np.sqrt(reader.S)*(tape['lo']-tape['hi'])/2
    choices,answer = word(z[0],targets)
    def forecast(first,**opts):
        series = z.copy()
        series[0] = first
        # Use only the differences at all later openings.
        panel = {'lo':series/np.sqrt(reader.S),'hi':-series/np.sqrt(reader.S)}
        return reader.replay(info,panel,mask,stop=WINDOW,**opts)['prob']
    prob = np.stack([forecast(c) for c in choices])
    dist = take.max(axis=2)
    if np.any((dist>0)&~mask[:t]) or np.any(take.min(axis=2)>0):
        raise ValueError('invalid destination or repeated reading')
    early = np.arange(t)[:,None]<dist
    if np.any(np.ptp(prob[:,early],axis=0)>1.e-12):
        raise ValueError('influence before propagation')
    for opts in ({'force':0.},{'carry':False}):
        alt = np.stack([forecast(c,**opts)[dist>0] for c in choices])
        if np.any(np.ptp(alt,axis=0)>1.e-12):
            raise ValueError('sensitivity without a carrier or force')
    groups = {}
    for d in (1,2,3):
        for name,where in [('forward',take[:,:,0]),('return',take[:,:,1]),('both',dist)]:
            use = where>=d
            q = prob[:,use]
            plus = signs[:t][use]>0
            score = np.log(np.clip(np.where(plus,q,1-q),1.e-14,1)).sum(axis=1)
            groups[f'{name}{d}'] = dict(n=len(plus),spread=int(np.sum(np.ptp(q,axis=0)>.01)),
                log_weights=(score-logsumexp(score)).tolist())
    raw = reader.replay(info,tape,mask,stop=WINDOW)['prob']
    return dict(groups=groups,truth=answer,targets=targets,midpoint=float(np.max(abs(raw-prob[answer]))))


def run(distributed=False):
    rows = {key:trial(key,distributed) for key in [f'L{l}-{s}' for l,s in BOOKINGS]}
    doc = dict(records=rows)
    for level,parts in [('L1',list(rows.values())[:4]),('L2',list(rows.values())[4:]),
                        ('shorter',list(rows.values())[5:])]:
        panel = {}
        for group in parts[0]['groups']:
            entries = [p['groups'][group] for p in parts]
            score = field_tag.randomization([e['log_weights'] for e in entries],
                                            [p['truth'] for p in parts])
            panel[group] = dict(n=sum(e['n'] for e in entries),
                                spread=sum(e['spread'] for e in entries),**score)
        doc[level] = panel
    return doc


if __name__=='__main__':
    data = {name:run(flag) for name,flag in [('distributed',True),('local',False)]}
    (HERE/'flight_hand.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for level in ['L2','shorter','L1']:
        for k,r in data['distributed'][level].items():
            print(level,k,r['n'],r['spread'],r['correct'], round(r['gain_over_uniform'],4),r['tail_count'],r['p'])
