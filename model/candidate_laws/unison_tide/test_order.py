"""Compare independent public-reference recursions and actual ordered contact codes."""
import json
import numpy as np
import pytest

from ..chime import sphere
from . import order


def test_link_walk_and_trigger_counts():
    folder = order.HERE/'records'/'L1-2502'
    log = json.loads((folder/'home.json').read_bytes())
    links = log['neighbors']
    with np.load(folder/'versions.npz',allow_pickle=False) as data:
        hand = data['hand'][:log['passes']]
    frontier = [{0}]
    for _ in range(16):
        prev = frontier[-1]
        frontier.append(prev.union(*(set(links[i]) for i in prev)))
    hops = order.distances(links,0)
    for length in (4,6,8,12,16):
        test = order.diamond(hops,hand,length)
        layers = [frontier[t]&frontier[length-t] for t in range(1,length)]
        assert test['widths']==list(map(len,layers))
        for offset,key in [(0,'first_signs'),(len(hand)-length-1,'last_signs')]:
            assert sum(int(hand[t+offset,i]!=0) for t,layer in enumerate(layers,1) for i in layer)==test[key]
    with pytest.raises(ValueError):
        order.diamond(hops,hand,len(hand))


def test_first_witness_reversing_one_comparison():
    folder = order.HERE/'records'/'L1-2502'
    log = json.loads((folder/'home.json').read_bytes())
    example = order.transfers(log)['example']
    assert example['homes']==[0,4,7] and example['write']==14
    assert 7 not in log['neighbors'][0]
    visits,pairs,idx,*_ = order.candidate.appointments(log)
    assert visits[0][-1]==visits[7][-1]==4 and visits[4][:2]==[0,7]
    # Independent replay of this write in the recorded contact order.
    codes = sphere._codes(log).reshape(80,-1,3)
    t = 13
    with np.load(folder/'pass.npz',allow_pickle=False) as tape:
        decisions = tape['lo'][t,idx]>tape['hi'][t,idx]
    def finish(perturb):
        state = (codes[:,t,0]//27).astype(int)
        for (i,j),coin in zip(pairs,decisions,strict=True):
            if perturb and (i,j)==(0,4):
                coin = not coin
            a,b = state[i],state[j]
            state[i] = (a+b)//2+int(coin)*((a+b)%2)
            state[j] = a+b-state[i]
        return state
    actual,control = finish(False),finish(True)
    np.testing.assert_array_equal(actual,codes[:,t,-1]//3%3)
    assert actual[7]==2 and control[7]==1


def test_openings_and_contacts():
    rows = json.loads((order.HERE/'order.json').read_bytes())['trials']
    archive = {}
    for name in ('manifest.json','repeat_manifest.json'):
        archive.update(json.loads((order.HERE/name).read_bytes()))
    assert len(rows)==len(archive)==16
    for row in rows:
        source = archive[row['key']]
        assert all(r['active_sha256']==row['active_sha256'] for r in source['receipts'])
        assert row['receivers']==[0,row['homes']-1]
        assert row['contacts']['witnesses']>0
        assert row['active_versions']==source['writes']*row['homes']
        assert row['signs']==source['signs']
    assert len({t['graph_sha256'] for t in rows})==2
