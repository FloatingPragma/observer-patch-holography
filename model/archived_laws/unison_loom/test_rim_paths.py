"""Replay actual incoming values with one vote changed and verify the path certificates."""
from collections import defaultdict
import json

import numpy as np
import pytest

from ..chime import sphere
from ..unison.candidate import appointments
from . import rim_range as rr, rim_chain as chain, rim_pairs,reader
from .latency import packet
from .remote_trips import HERE,KEYS,Visits


def stored(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


def groups(info):
    visits,pairs,index,*_ = appointments(info)
    return [(index[ids],a,b) for ids,a,b,*_ in sphere._layers(pairs,visits,False)]


def replay(gates,x,coins):
    before = np.empty((len(x),coins.shape[1],2),np.int8)
    gain = np.empty(coins.shape,np.int8)
    for ids,a,b in gates:
        u,v = x[:,a],x[:,b]
        total = u+v
        out = total//2+(total&coins[:,ids])
        before[:,ids,0],before[:,ids,1] = u,v
        gain[:,ids] = out-u
        x[:,a],x[:,b] = out,total-out
    return before,gain


def verify_changes(info,tape,b,events):
    # Independent full propagation. Use early layers and the actual outcomes,
    # independently reversing each candidate. Bucket by write and edge.
    gates = groups(info)
    mesh = reader.layout(info)
    votes = (tape['lo']>tape['hi']).astype(np.int8)
    by_time = defaultdict(list)
    for kind,rows in events.items():
        for v in rows:
            by_time[v['w']-1].append((kind,v))
    for t,group in by_time.items():
        flip = sorted({v['seam'] for _,v in group})
        loc = {e:i+1 for i,e in enumerate(flip)}
        m = len(flip)+1
        x = np.tile(np.array(b.ends[t-1],np.int8),(m,1))
        coins = np.tile(votes[t],(m,1))
        coins[np.arange(1,m),flip] ^= 1
        y,g = replay(gates,x,coins)
        assert x[0].tolist()==b.ends[t]
        before = x.copy()
        y2 = g2 = None
        if t+1<b.T:
            y2,g2 = replay(gates,x,np.tile(votes[t+1],(m,1)))
            assert x[0].tolist()==b.ends[t+1]
        # Forward reach computed from disjoint gate layers, independently
        # of the reverse cone. Mask marks the end of the altered choice.
        dirty = np.zeros((m,b.n),bool)
        previous = np.zeros((m,b.M,2),bool)
        trigger = np.zeros((m,b.M),bool)
        trigger[np.arange(1,m),flip] = True
        for ids,a,c in gates:
            previous[:,ids,0],previous[:,ids,1] = dirty[:,a],dirty[:,c]
            reach = dirty[:,a]|dirty[:,c]|trigger[:,ids]
            dirty[:,a],dirty[:,c] = reach,reach
        for name,v in group:
            edge,c,d,w = v['seam'],v['C'],v['D'],v['receiver_seam']
            k = loc[edge]
            assert set(mesh.pair[edge])=={c,v['third']} and set(mesh.pair[w])=={c,d}
            assert int(y[0,edge].sum())%2==1
            index = int(mesh.pair[w,1]==c)
            if name=='same':
                assert not previous[k,w,1-index]
                val = y
            else:
                assert not dirty[k,d]
                assert 0 in before[k] and 2 in before[k]
                val = y2
            assert val[0,w,index]==v['incoming']
            assert val[k,w,index]==v['alternative']!=v['incoming']
            if name=='isolated':
                assert before[k,c]!=before[0,c] and before[k,d]==before[0,d]
                assert np.array_equal(x[k],x[0])
                assert np.flatnonzero(g[k]!=g[0]).tolist()==[edge]
                assert np.flatnonzero(g2[k]!=g2[0]).tolist()==[edge]
                assert g[k,edge]+g2[k,edge]==g[0,edge]+g2[0,edge]


def verify_network(doc,events,early):
    allowed = {(x['a'],x['b'],x['t'],x['u'],x['receipt']['seam']) for x in events}
    def follow(a,t,path):
        for e in path:
            assert e['a']==a and t<=e['t']<e['u']
            assert (a,e['b'],e['t'],e['u'],e['receipt']['seam']) in allowed
            a,t = e['b'],e['u']
        return a,t

    leg = doc['single']
    src = leg['early']
    assert src in early
    follow(src['D'],src['w'],leg['legs'])
    assert all({e['a'],e['b']}=={src['C'],src['D']} for e in leg['legs'])
    net = doc['network']
    keys = set()
    for v in net['prefix']:
        r = v['early']
        assert r in early
        a,t = follow(r['D'],r['w'],v['path'])
        assert a==net['home'] and t<=net['t']
        keys.add(frozenset([r['C'],r['D']]))
    follow(net['home'],net['t'],net['legs'])
    assert net['count']==sum(x['credit'] for x in net['legs'])
    for e in net['legs']:
        if e['credit']:
            assert frozenset([e['a'],e['b']]) in keys

    # Reverse dynamic programming for every single pair, without greedy choices.
    best = defaultdict(int)
    scores = {}
    for e in sorted(events,key=lambda x:-x['t']):
        a,b,t,u = (e[x] for x in ['a','b','t','u'])
        best[a,b,t] = max(best[a,b,t],1+best[b,a,u])
        for s in range(t):
            if best[a,b,s]>=best[a,b,t]:
                break
            best[a,b,s] = best[a,b,t]
    for v in early:
        scores[v['D'],v['w'],v['C']] = best[v['D'],v['C'],v['w']]
    assert max(scores.values())==leg['count']==len(leg['legs'])


@pytest.mark.parametrize('key',KEYS)
def test_replay(key):
    info,tape,*_ = packet(key)
    book = Visits(key)
    events = dict(same=list(chain.immediate(info,book)),isolated=list(rr.delayed(info,book)),
                  next=list(rim_pairs.extended(info,book)))
    verify_changes(info,tape,book,events)
    saved = stored('rim_chain')[key]
    for tag in ['same','isolated','next','both']:
        keep = ['same','next'] if tag=='both' else [tag]
        edges = [e for name in keep for e in chain.links(events[name],int(name!='same'))]
        verify_network(saved[tag],edges,events['isolated'])
    load = stored('rim_range')['records'][key]
    assert rr.select(events['isolated'])==load['next']['events']
    assert rr.select(list(rr.four(info,book)))==load['four']['events']

    # Independent comparison of the far/near changes using the raw contact digits.
    codes = sphere._codes(info).reshape(book.n,book.T,3).astype(int)
    for v in saved['repeat']['switches']:
        d,b,a,c = v['D_to_C']
        for w,far in [(v['first'],v['far_first']),(v['second'],not v['far_first'])]:
            assert (codes[[d,b,a,c],w-1,0]//27).tolist()==v['initial']
            assert bool(codes[d,w-1,0]//9%3==1)==far
            assert bool(codes[c,w-1,0]//9%3==1)!=far
