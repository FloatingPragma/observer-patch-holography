"""Verify angular supports by direct maximization, then score the held-out loop values."""
from itertools import combinations, product
import json
import numpy as np

from . import bearing_budget as bb, later, outer_sky, reach, reader, surface
from .latency import packet
from .law import HERE
from ..unison.round_screen.geometry import chart


def nearest(src,target):
    """Closest chord over the entire spherical triangle, including sides and interior."""
    if np.min(np.linalg.solve(src.T,target))>=-1.e-11:
        return 0.
    cosine = np.max(src@target)
    for side in combinations(src,2):
        A = np.array(side)
        weights = np.linalg.solve(A@A.T,A@target)
        if min(weights)>=-1.e-11:
            cosine = max(cosine,np.linalg.norm(weights@A))
    return np.sqrt(max(0.,2-2*cosine))


def test_outer_readings():
    center = np.ones(3)/np.sqrt(3)
    assert nearest(np.eye(3),center)==0.
    assert nearest(np.eye(3),-center)>1.7
    data = json.loads((HERE/'outer_sky.json').read_bytes())
    summed = {k:[] for k in data['all']}
    for key,row in data['records'].items():
        info,tape,_,j,_,_,_,B = packet(key)
        mesh = reader.layout(info)
        candidates = [r for r in later.verified(info,tape)[1] if 8<=r[0]+1<=22]
        _,_,remote = bb.test_map(info,B,candidates)
        lower = outer_sky.chords(info,candidates,remote)
        slow = surface.frame(info)['V'][:,:3]
        for xyz in (slow/np.linalg.norm(slow,axis=1)[:,None],chart(info['faces']).xyz):
            for i,(_,edge,_) in enumerate(candidates):
                for h in mesh.pair[edge]:
                    for f in np.flatnonzero(remote):
                        assert lower[i,f]<=nearest(xyz[info['faces'][h]],xyz[f])+1.e-10
        triples = list(combinations(range(len(lower)),3))
        pick = triples[int(np.argmax([np.all(lower[list(c)]>4/3,axis=0).sum() for c in triples]))]
        rows = [candidates[i] for i in pick]
        assert row['events']==[[t+1,e] for t,e,b in rows]
        z = (tape['lo'][0]-tape['hi'][0])/(2*np.sqrt(3))
        loss = []
        for word in range(8):
            flux = j[:44].copy()
            for i,(t,e,b) in enumerate(rows):
                diff = ((word>>i)&1)-b
                flux[t,e] += diff
                flux[t+1,e] -= diff
            assert np.array_equal(flux,j[:44])==(word==row['truth'])
            diff = tape['rate'][:44]-reach.independent(info,z,flux)
            loss.append(np.sum(diff**2,axis=(0,2))/6)
        for k,panel in row['tests'].items():
            mask = np.all(lower[list(pick)]*float(k)>1,axis=0)
            assert np.flatnonzero(mask).tolist()==panel['corners']
            scores = -np.array(loss)[:,mask].sum(axis=1)
            np.testing.assert_allclose(scores-scores[0],panel['scores'],atol=1.e-5,rtol=1.e-8)
            summed[k].append(scores-scores[row['truth']])
    for k,expected in [('0.5',4096),('0.6',520),('0.75',4),('1.0',4)]:
        assert sum(sum(q)>=-1.e-8 for q in product(*summed[k]))==expected==data['all'][k]['tail']
        assert sum(sum(q)>=-1.e-8 for q in product(*summed[k][1:]))==data['shorter'][k]['tail']
