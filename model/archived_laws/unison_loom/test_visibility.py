"""Check the two-alternative resolution using the independent matrix reader."""
import json
from math import erf,sqrt

import numpy as np
import pytest

from . import reach, visibility
from .latency import packet
from .remote_trips import HERE, KEYS

DATA = json.loads((HERE/'visibility.json').read_bytes())


@pytest.mark.parametrize('key',KEYS)
def test_pair(key):
    run = DATA['runs'][key]
    file = json.loads((HERE/'repeated.json').read_bytes())['runs'][key]
    corners = [x['corner'] for x in file['stations'] if x['d']>=2 and x['k']>=1]
    info,tape,_,j,_,_,_,B = packet(key)
    j = j[:file['stop']]
    raw = tape['rate'][:len(j),corners]
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    yes = reach.independent(info,z,j)[:,corners]
    for trial,times in zip(run['reports'],file['times'],strict=True):
        assert times['edge']==trial['edge']
        e = times['edge']
        # Earliest sample by repeated expansion over all incident seams.
        hit = B[e]!=0
        distance = np.zeros(len(hit),int)
        while not hit.all():
            distance[~hit] += 1
            hit = (B[:,hit]!=0).any(axis=1)
            hit = (B[hit]!=0).any(axis=0)
        assert distance.max()<=11
        matches = {}
        for name,w in [('early',times['first']),('late',times['later'])]:
            observed = trial[name]
            assert w==observed['start']
            alt = j.copy()
            flip = 1 if tape['lo'][w-1,e]<tape['hi'][w-1,e] else -1
            alt[w-1,e] += flip
            alt[w,e] -= flip
            no = reach.independent(info,z,alt)[:,corners]
            ll = np.sum((raw-no)**2-(raw-yes)**2,axis=2)/6
            v = np.sum((yes-no)**2,axis=2)/3
            first = w+distance[corners]
            end = len(j)-times['later']+w
            for label,s in observed['results'].items():
                def exposure(a):
                    if label=='first':
                        return a[first,np.arange(len(first))]
                    return a[:end if label=='equal' else len(a)].sum(axis=0)
                info_per_loop = exposure(v)
                assert s['log_gain']==pytest.approx(exposure(ll).sum(),abs=5.e-4)
                assert s['v']==pytest.approx(info_per_loop.sum(),abs=5.e-4)
                # A scalar likelihood threshold half way between the projected means.
                p = np.array([.5+.5*erf(sqrt(i/8)) for i in info_per_loop])
                assert s['local_best']==pytest.approx(p.max(),abs=1.e-6)
                assert s['qualified']==np.sum(p>=.90)
                if name=='early':
                    matches[label] = p
                else:
                    assert trial['both'][label]['count']==np.sum(np.minimum(matches[label],p)>=.90)


def test_resolution():
    assert visibility.accuracy(0)==.5
    assert visibility.accuracy(visibility.THRESHOLD)==pytest.approx(.90)
    assert visibility.summarize(DATA['runs'])==DATA['total']


def test_single_listener():
    from .test_remote_loops import replay
    item = DATA['listener']
    key = item['sphere']
    info,tape,_,j,_,_,_,_ = packet(key)
    pairs,_,_ = visibility.choices(visibility.Visits(key))
    calls, = [p for p in pairs if p[0]['launch'][1]==item['edge']]
    raw = tape['rate'][:60,item['corner']]
    assert item['corner'] in info['faces'][item['home']]
    np.testing.assert_array_equal(item['readings'],raw)
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    truth = sum(int(tape['lo'][r['launch'][0]-1,item['edge']]>
                    tape['hi'][r['launch'][0]-1,item['edge']])<<i for i,r in enumerate(calls))
    assert truth==item['truth']==3
    scores = []
    for w in range(4):
        ledger = replay(info,tape,j,[r for i,r in enumerate(calls) if (w^truth)>>i&1])
        x = reach.independent(info,z,ledger[:60])[:,item['corner']]
        scores.append(-np.cumsum(np.sum((x-raw)**2,axis=1))/6)
    scores = np.array(scores).T
    scores -= scores[:,[0]]
    np.testing.assert_allclose(scores,item['scores'],atol=1.e-5)
    assert scores[-1].argmax()==truth
    assert scores[31,1]==scores[31,3]>scores[31,0]==scores[31,2]
    assert DATA['total']['equal']['both']==1
    assert DATA['total']['first']['late']['best_pooled']<.501
