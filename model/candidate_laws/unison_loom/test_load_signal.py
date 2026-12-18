"""Independent dense contact replay of every advertised pulse, plus clock and detector controls."""
from collections import Counter
import json
import numpy as np
import pytest

from ..chime import sphere
from ..unison.candidate import appointments
from . import load_signal as ls, return_meter as meter, return_clock as clock
from .latency import packet
from .law import BOOKINGS, HERE


def full_replay(key,found):
    """Use all gates in serial order, no sparse response and no mark in the hardware."""
    info,tape,*_ = packet(key)
    visits,pairs,index,*_ = appointments(info)
    pair = [(int(a),int(b)) for a,b in pairs]
    n,m = len(visits),len(pair)
    order = np.asarray(index)
    locate = np.argsort(order).tolist()
    coin = (tape['lo'][:,order]>tape['hi'][:,order]).astype(int).tolist()
    directions = sphere._codes(info).reshape(n,-1,3).astype(int)
    # Reconstruct prefixes once, using only earlier comparison decisions.
    loads = list(info['initial_loads'])
    opened = []
    for w,draws in enumerate(coin):
        opened.append(loads.copy())
        for (a,b),choice in zip(pair,draws,strict=True):
            s = loads[a]+loads[b]
            loads[a] = (s+choice)//2
            loads[b] = s-loads[a]
        np.testing.assert_array_equal(loads,directions[:,w,2]//3%3)
    for r in found:
        t,e = r['launch']
        v,g = r['contact']
        start,finish = locate[e],locate[g]
        a,b = r['sender'],r['via']
        code = directions[a,v-1,visits[a].index(r['inbound'])]
        assert code//9%3==r['incoming']
        assert (r['incoming']!=1)==r['sent']
        # The route, admission and terminal inputs are checked with the launch
        # coin entirely removed, by forcing each possible output assignment.
        active = opened[t-1].copy()
        quiet = active.copy()
        node = None
        road = [a,b]
        tag = [[t,e]]
        for w in range(t-1,v):
            for k,(p,q) in enumerate(pair):
                if w==t-1 and k==start:
                    assert active==quiet and active[b]==1 and active[a]==1+r['kind']
                    active[a],active[b] = 1,active[a]
                    node = b
                    continue
                mark = (w==v-1 and k==finish)
                if node==p or node==q:
                    neighbor = q if node==p else p
                    assert active[node]==1+r['kind'] and quiet[node]==1
                    assert active[neighbor]==1 and (neighbor==a)==mark
                    if not mark:
                        assert quiet[neighbor]==1
                    else:
                        assert node==r['inbound']
                        road.append(a)
                        tag.append([w+1,g])
                choice = coin[w][k]
                for current in (quiet,active):
                    total = current[p]+current[q]
                    current[q] = total//2+(1-choice)*(total%2)
                    current[p] = total-current[q]
                if mark:
                    assert (active==quiet)==r['reunion']
                    assert (active[a]==1+r['kind'])==r['enters_if_sent']
                    assert (active if r['sent'] else quiet)[a]==code//3%3
                    break
                if node is not None and active[node]==1:
                    node = neighbor
                    road.append(node)
                    tag.append([w+1,int(order[k])])
            if w<v-1:
                assert 0 in active and 2 in active and 0 in quiet and 2 in quiet
        assert road==r['path'] and tag==r['moves']


@pytest.mark.parametrize('key',[f'L{l}-{s}' for l,s in BOOKINGS])
def test_returns(key):
    first,other = ls.Visits(key),ls.Visits(key,True)
    assert first.edge!=other.edge
    counts,found = first.scan()
    assert (counts,found)==other.scan()
    assert sum(counts.values())==sum((a+b)%2 for a,b,*_ in first.raw)
    file = json.loads((HERE/'load_signal.json').read_bytes())[key]
    assert ls.ledger(key)==file
    assert file['counts']==counts
    assert file['heard']==[r['launch'] for r in found]
    assert file['selected']==[r for r in found if ls.shuttle(r) or r['sender']==0]
    full_replay(key,found)
    for r in found:
        if ls.four(r):
            (s,i),(u,j),(v,k),(t,h) = r['moves']
            assert i==h and j==k and t-s==1+v-u
            assert r['steps']==3*(t-s)


def test_meter():
    """Build the detector sums and noise variances directly by instrument address."""
    book = json.loads((HERE/'load_signal.json').read_bytes())
    result = json.loads((HERE/'return_meter.json').read_bytes())
    readings,templates = {},[{},{}]
    for key,history in book.items():
        if not key.startswith('L2'):
            continue
        info,tape,*_ = packet(key)
        mesh = meter.reader.layout(info)
        # Ordered ring products in the independent orientation convention.
        side = [[] for _ in mesh.pair]
        for corners,ids,back in mesh.rings:
            for f,row,rev in zip(corners,ids,back,strict=True):
                for e,flip in zip(row,rev,strict=True):
                    side[e].append((f,(-2 if flip else 2)/len(row)))
        for event in history['selected']:
            if not ls.shuttle(event):
                continue
            for (w,e),home in zip(event['moves'][1:3],event['path'][2:4],strict=True):
                i = w-1
                if i==0 or w==len(tape['lo']):
                    continue
                a,b = mesh.pair[e]
                gain = event['kind']*(1 if home==a else -1)
                templates[int(event['sent'])][key,i,e] = gain
                readings[key,i,e] = (tape,side[e])
    assert [len(w) for w in templates]==[228,253]
    table = result['audit']['inside']['readings']
    for mode,factors in [('positive',(0,1)),('silent',(1,0)),('difference',(-1,1))]:
        for test,(a,b) in zip(['current','adjacent','joint','discrepancy'],
                              [(1,0),(0,1),(.5,.5),(1,-1)],strict=True):
            weights = Counter()
            obs = 0.
            for factor,coords in zip(factors,templates,strict=True):
                for (key,i,e),value in coords.items():
                    tape,ends = readings[key,i,e]
                    w = factor*value/len(coords)
                    for t,u in [(i,a),(i-1,-b)]:
                        weights[key,'close',t,e] += u*w
                        obs += u*w*tape['close'][t,e]
                    for t,u in [(i,-a),(i+1,b)]:
                        for name in ['lo','hi']:
                            weights[key,name,t,e] += u*w/2
                            obs += u*w*tape[name][t,e]/2
                    for f,turn in ends:
                        for index,m in [(1,2/5),(3,-3/5)]:
                            y = w*(a+b)*turn*m
                            weights[key,index,i,f] += y
                            obs += y*tape['rate'][i,f,index]
            var = sum((6 if k[1] in ['lo','hi'] else 3)*z*z for k,z in weights.items())
            assert table[mode][test]['estimate']==pytest.approx(obs,abs=1.e-10)
            assert table[mode][test]['sd']==pytest.approx(np.sqrt(var),abs=1.e-10)
    again = meter.run()
    for panel in ['all','omit6093']:
        for name,data in again[panel].items():
            assert data==pytest.approx(result[panel][name],abs=1.e-9)


def test_clock():
    table = json.loads((HERE/'return_clock.json').read_bytes())
    # No replay should depend on the measured sign itself.
    again = clock.run()
    for key,row in again['results'].items():
        assert max(row['deviations'])<1.e-5
        assert row['trips']==table['results'][key]['trips']
        for x,y in zip(row['detail'],table['results'][key]['detail'],strict=True):
            assert x['launch']==y['launch']
            for a,b in zip(x['marks'],y['marks'],strict=True):
                assert a==pytest.approx(b,abs=1.e-6)
    for name,fit in again['tests'].items():
        prior = table['tests'][name]
        for label in ('cycles','n','plus'):
            assert fit[label]==prior[label]
        for label in ('vs_zero','vs_extra','rate'):
            np.testing.assert_allclose(fit[label],prior[label],atol=2.e-5,rtol=0.)
    for name,row in again['free'].items():
        np.testing.assert_allclose(row['modular'],table['free'][name]['modular'],atol=.004)
    assert again['free']['spans']['modular'][0]<0
    assert again['free']['stationary']['modular'][0]>.35
    assert again['tests']['either']['n']==205
    assert again['tests']['repeat']['n']==4


def test_ranges():
    from scipy.integrate import quad
    from .return_range import run
    data = run()
    prior = json.loads((HERE/'return_range.json').read_bytes())
    assert data['pairs']==prior['pairs'] and len(data['pairs'])==3
    path, = [r for r in data['pairs'] if r['same']]
    assert path['gaps']==[15]*4
    assert path['route']==[168,171,169]
    assert sum(r['two'] for r in data['stations'].values())==83
    assert data['stations']==prior['stations']
    assert 168 in data['stations']['L2-8093']['senders']
    assert 169 in data['stations']['L2-8093']['reflectors']
    for name,entry in data['calibrations'].items():
        assert entry==pytest.approx(prior['calibrations'][name],rel=1.e-9,abs=0)
        g = entry['gamma']
        for t,speed in [(0,entry['first_speed']),(15,entry['second_speed'])]:
            # Integrate the two legs in the proposed chart, including the later one.
            x = entry['outgoing']
            for start,end in [(t,t+x),(t+x+1,t+2)]:
                sep = quad(lambda u:speed*np.exp(-g*u),start,end,epsabs=1.e-35)[0]
                assert sep==pytest.approx(entry['initial_range'],rel=1.e-10,abs=0)
        assert entry['first_speed']*np.exp(15*g)==pytest.approx(.5)
