"""Verify the one-crossing claims without reconstructing any hand path."""
import json

import numpy as np
import pytest

from . import carriage as cr
from .law import HERE


def test_placement_from_the_two_local_words():
    result = json.loads((HERE/'carriage.json').read_text())
    for key,tests in result['placement'].items():
        info = cr.cf.receive(HERE/'records'/key)[0]
        words = cr.sphere._codes(info).reshape(320,-1,3).astype(int)
        swaps = ((words//27 != words//3%3) &
                 ((words//27+words//9%3)%2 == 1))
        triangles = [set(face) for face in info['faces']]
        labels = [set(i for i,f in enumerate(triangles) if u in f)
                  for u in range(max(map(max,triangles))+1)]
        peers = info['partners']
        for name,r in tests.items():
            stop = 24 if name=='forecast' else info['passes']
            paths = set()
            for i,journal in enumerate(swaps[:,:stop]):
                for t in np.flatnonzero(journal.any(axis=1)):
                    slot = np.flatnonzero(journal[t])[0]
                    j = peers[i][slot]
                    if not swaps[j,t,peers[j].index(i)+1:].any():
                        paths.add((t+1,i,j))
            ind = {tuple(sorted([i,j])) for _,i,j in paths}
            assert len(ind)==r['distinct']
            proof = r['witness']
            homes = labels[proof['vertex']]
            assert sorted(homes)==proof['homes']
            assert len(proof['paths'])==2*len(homes)
            covered = set()
            for t,i,j in proof['paths']:
                assert (t,i,j) in paths
                u,v = triangles[i]^triangles[j]
                assert labels[u].isdisjoint(labels[v])
                covered.add(tuple(sorted([i,j])))
            assert covered=={tuple(sorted([h,j])) for h in homes for j in peers[h]}
            assert result['travel_per_write'] < np.sqrt(3)/4
            assert r['bound'] > result['travel_per_write']
            # A slower trip could always join centroids in two steps.
            assert 1/np.sqrt(3) < 2*result['travel_per_write']


def test_phase_bound():
    book = json.loads((HERE/'manifest.json').read_text())
    saved = json.loads((HERE/'carriage.json').read_text())
    d,n = cr.sample('L2-6093',book)
    d = d[n<=1]
    high = cr.upper_bound(d)
    for x,y in [(.01,.01),(.081,.079),(.4,.2),(.99,.75)]:
        phase = cr.phases(d)@np.array([x,y])*2*np.pi
        p = cr.cf.plus(d,phase)
        ll = np.log(np.where(d['plus'],p,1-p)).sum()
        assert high(x,x,y,y)==pytest.approx(ll)
        assert high(x-.001,x+.001,y-.001,y+.001)>=ll-1.e-10
        if x==y:
            assert ll==pytest.approx(cr.cf.score(d,x*2*np.pi))
    run = cr.run()
    for name in ['all','shorter','first']:
        assert saved[name]['ratio_min']==pytest.approx(run[name]['ratio_min'],abs=.0001)
        assert run[name]['signs']==saved[name]['signs']
