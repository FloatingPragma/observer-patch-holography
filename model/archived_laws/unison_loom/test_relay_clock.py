"""Independent arithmetic and contact checks for the two response comparisons."""
from decimal import Decimal as D, localcontext
import json

import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path

from . import active_relay, delivery_rate, final_bit, phase_witness as pw
from .remote_trips import HERE, KEYS, Visits
from .latency import packet
from .test_shutter import gates
from .test_remote_loops import lags
from . import reader


def read(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


def sin_d(x):
    # Separate high precision calculation. Compute cosine by a real series
    # and double with sin(2x)=2sin(x)cos(x) and cos(2x)=2cos(x)^2-1.
    a = x/D(4096)
    assert abs(a)<1
    c = term = D(1)
    s = a
    for i in range(2,70,2):
        term *= -a*a/(i*(i-1))
        c += term
        s += a*term/(i+1)
    for _ in range(12):
        s,c = 2*c*s,2*c*c-1
    return s


def test_trig():
    with localcontext() as ctx:
        ctx.prec = 100
        for x in [0,1,-1,123,765,-1567,1<<20]:
            for k in [2,3]:
                a = x*pw.UNIT//200
                u,err = pw.sine(a,k)
                assert abs(sin_d(D(a)/(pw.UNIT*k))*pw.UNIT-u)<=err
    with pytest.raises(ValueError):
        pw.sine(0,0)


def scalar(B,j,corner):
    # A separate leapfrog on edges, with no second difference in the loop variables.
    with localcontext() as ctx:
        ctx.prec = 85
        edge = [D(0) for _ in B]
        vel = edge.copy()
        sites = [np.flatnonzero(row).tolist() for row in B]
        def loops():
            angle = [D(0) for _ in B.T]
            for i,pair in enumerate(sites):
                for a in pair:
                    angle[a] += edge[i] if B[i,a]>0 else -edge[i]
            return angle
        deg = (B!=0).sum(axis=0).tolist()
        for t in j.astype(int).tolist():
            phase = loops()
            field = [(sin_d(q/3)+sin_d(q/2))*12/(5*k) for q,k in zip(phase,deg,strict=True)]
            for i,pair in enumerate(sites):
                vel[i] += t[i]-sum(field[g] if B[i,g]>0 else -field[g] for g in pair)
                edge[i] += vel[i]/3
        return loops()[corner]


def test_continuation():
    data = read('phase_witness')
    assert pw.run()==data
    for key,x in data.items():
        info,tape,_,j,_,_,_,B = packet(key)
        e,t = x['seam'],x['late']
        label = x['label']
        gain = j[:label-1]
        alt = pw.late_change(gain,t,e,tape['lo'][t-1,e]>tape['hi'][t-1,e])
        a,b = [scalar(B,y,x['corner']) for y in [gain,alt]]
        with localcontext() as ctx:
            ctx.prec = 80
            assert abs((b-a)*pw.UNIT-int(x['midpoint']))<=int(x['error'])
        assert int(x['error'])<abs(int(x['midpoint']))<pw.UNIT-int(x['error'])


@pytest.mark.parametrize('key',KEYS)
def test_inboxes_and_swaps(key):
    orig = read('final_bit')[key]
    cases = final_bit.select(key)
    assert final_bit.receive(key,cases)==orig['receipts']
    assert cases==orig['cases']
    info,tape,_,j,_,_,_,B = packet(key)
    book = Visits(key,True)
    adj = np.zeros((book.n,book.n))
    for a,b in book.pair:
        adj[a,b] = adj[b,a] = 1
    dist = shortest_path(adj,directed=False,unweighted=True).astype(int)
    mesh = reader.layout(info)
    for row in cases:
        a,b,r = row['source'],row['peer'],row['listener']
        assert row['receipt']==book.T+dist[a,r]
        assert row['peer_receipt']==book.T+dist[b,r]
        delay = lags(mesh,row['seam'])
        assert row['w']-row['s']-max(delay[r],delay[row['control_peer']])-1==row['opening']>=3
        assert row['w']+1<=row['s']+row['d']
    change = gates(info,tape)
    for panel in read('active_relay').values():
        for r in panel['records']:
            if r['key']!=key:
                continue
            e,t = r['seam'],r['later']
            g = j[:r['through']]
            alt = active_relay.flip(book,g,t,e)
            assert np.sum(alt!=g)==r['changed']
            loads = np.array(book.ends[t-2],np.uint8)
            # For later steps the independent replay takes the original coins.
            from ..unison.candidate import appointments
            from ..chime import sphere
            visits,pairs,index,*_ = appointments(info)
            layers = sphere._layers(pairs,visits,False)
            for u in range(t-1,len(g)):
                assert 0 in loads and 2 in loads
                if u==t-1:
                    actual = change(loads,u,e)
                else:
                    bit = (tape['lo'][u,index]>tape['hi'][u,index]).astype(np.uint8)
                    code = sphere._pass(loads,layers,bit).astype(int)
                    x = code[mesh.pair[:,0],mesh.slot[:,0]]
                    actual = x//3%3-x//27
                np.testing.assert_array_equal(alt[u],actual)
            cert = r['certificate']
            assert int(cert['radius'])<abs(int(cert['mid']))<pw.UNIT-int(cert['radius'])
            assert t<cert['label']<=len(g)


def test_rates():
    rates = delivery_rate.run()
    for name,x in rates.items():
        assert x['total']==pytest.approx(read('delivery_rate')[name]['total'],abs=.0001)
    assert rates['through_52']['total']['upper']<.041
    assert rates['active_only']['total']['upper'] is None
    assert len(read('active_relay')['seam']['records'])==7
