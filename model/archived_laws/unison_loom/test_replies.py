"""Independent checks of timing, orientation and the two-step reading on the delivered packets."""
import json
import numpy as np
import pytest

from . import latency as lt, return_turn as rt, first_reply, seam_reply
from . import reader, connection
from .law import HERE


def load(file):
    return json.loads((HERE/(file+'.json')).read_bytes())


def test_latency_statistics():
    # Check the projection and covariance by pulling weights back one sample at a time.
    info,tape,_,j,o,c,z,B = lt.packet('L1-8092')
    t = 6
    a,m,V,Q = lt.products(j[:t],o[1:t+1],c[:t],z[:t],B)
    L = np.tri(t)
    close = c[:t]-L@j[:t]
    w = np.linalg.solve(np.eye(t)+L@L.T/4,np.hstack([close,lt.delayed(close)]))
    weights = np.stack(np.hsplit(w,2))
    for i,u in enumerate(weights):
        assert a[i]==pytest.approx(np.sum(u*(o[1:t+1]-L@j[:t])))
        for k in range(2):
            predicted = (z[:t] if k==0 else lt.delayed(z[:t]))
            assert m[i,k]==pytest.approx(-np.sum(u*(L@predicted@B.T)))
        for h,v in enumerate(weights):
            assert V[i,h]==pytest.approx(3*np.sum(u*v))
            for k in range(2):
                for l in range(2):
                    f = sum(np.vdot(u[s+k:].sum(axis=0)@B,v[s+l:].sum(axis=0)@B)
                            for s in range(t))
                    assert Q[k,l,i,h]==pytest.approx(3*13*f/25)


def test_latency_outer():
    data = lt.run()
    saved = load('latency')
    for name,r in data.items():
        for kind,x in r.items():
            ref = saved[name][kind]
            assert x['outer']==pytest.approx(ref['outer'])
            for v,c in x['controls'].items():
                assert c['profile']==pytest.approx(ref['controls'][v]['profile'],abs=1.e-8)
                assert c['profile']<=c['at_declared']+1.e-9
                if c['profile']<=-2*np.log(.05):
                    assert x['outer'][0]<=float(v)<=x['outer'][1]
    assert data['L2']['weighted']['outer'][1]<.081
    assert data['shorter']['raw']['controls']['1.0']['tail_bound']<.0001


def test_first_reply():
    data = seam_reply.run()
    ref = load('first_reply')
    for g in ['L1','L2','shorter']:
        assert data['scores'][g]['reply']['tail']==ref['scores'][g]['sign'][1]['tail']
    assert data['scores']['L2']['paired']['tail']==21
    packet = first_reply.trial('L1-6092')
    for kind,row in packet.items():
        np.testing.assert_allclose(row['scores'],ref['observations']['L1-6092'][kind]['scores'],
                                   atol=1.e-8)
    z = np.linspace(-.8,1.2,12)
    keep = np.arange(len(z))%3!=0
    for kind in ['sign','fold']:
        choices,actual = first_reply.panels(z,keep,kind)
        np.testing.assert_allclose(choices[actual],z,atol=2.e-9)
        for i in range(len(choices)):
            other,word = first_reply.panels(choices[i],keep,kind)
            assert i==word
            np.testing.assert_allclose(choices,other,atol=2.e-9)


def test_back_path_by_matrix_rotation():
    info,tape,signs,j,o,c,z,B = lt.packet('L1-7092')
    rec = reader.replay(info,tape,signs,report=True,stop=4)
    mesh = connection.Mesh(info)
    lo = rec['loop']
    target = (2*lo[:,:,1]-3*lo[:,:,3])/5
    ee,gg,ff = rt.indices(B)
    for lag in [False, True]:
        pred = rt.path(B,lo,lag)
        for t in [1,2]:
            for k in [0,1,13,32,120,157,191,213]:
                e,g,f = ee[k],gg[k],ff[k]
                links = rec['U'][t].copy()
                sent = target[t-1,f]-(target[t-2,f] if lag and t>1 else 0.)
                shift = rt.H**2*B[e,f]*sent
                links[e] = links[e]@np.diag(np.exp(shift*reader.Y.diagonal()))
                traces = connection.channels(mesh.loops(links))
                value = (2*traces[g,1]-3*traces[g,3])/5
                assert pred[t-1,k]==pytest.approx(rt.H*B[e,g]*(value-target[t,g]),abs=1.e-10)


def test_return_turn():
    data = rt.run()['table']
    ref = load('return_turn')['table']
    for g in ['L1','L2','shorter']:
        for k,x in data[g].items():
            for name in ['retained','raw_delta','se','erase_z','measured_projection',
                         'projection_sd_bound','raw_delta_sd_bound']:
                assert x[name]==pytest.approx(ref[g][k][name],abs=2.e-7)
    assert data['L2']['omit_circulation']['erase_z']>11
    assert data['L2']['delay_circulation']['erase_z']>3
    assert data['L2']['omit_circulation']['projection_sd_bound']<.08
