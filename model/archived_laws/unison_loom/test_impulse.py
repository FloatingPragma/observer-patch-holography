"""Independent checks for the incoming predictions, clock readings and ambiguity."""
import json
from dataclasses import replace

import numpy as np
from scipy.sparse.csgraph import connected_components

from ..chime import sphere
from . import impulse_order as order, impulse_phase as phase, impulse_replay as ir
from . import impulse_inbox as inbox, impulse_events as events, impulse_home as home
from . import phase_records as pr, product_rank, product_replay as replay, cutoff_paths
from .latency import packet
from .law import HERE


def doc(stem):
    return json.loads((HERE/f'impulse_{stem}.json').read_bytes())


def test_height_and_charge_certificates():
    data = doc('order')
    assert sum(row['transfers'] for row in data.values())==6454
    assert sum(row['cycles'] for row in data.values())==121
    assert sum(len(row['steps']) for row in data.values())==412
    assert min(row['minimum_bits'] for row in data.values())>=229
    for key,row in data.items():
        d = pr.read(key)
        C = d.C.astype(int)
        A = C*order.orientation(C)
        assert np.all(A.sum(1)==0)
        pair = d.mesh.pair
        for j,step in zip(d.gains[:-1],row['steps'],strict=True):
            ids = j!=0
            assert not C[ids][:,step['pair']].any()
            D = j[ids,None]*A[ids]
            graph = (D<0).T@(D>0)
            # Strong components are independent of the height algorithm.
            assert connected_components(graph,connection='strong')[0]==len(C.T)
            H = order.certificate(A,j)
            assert max(H)==step['height']
            # A directed cut carries the sum of the delays across it.
            missed = np.linspace(.5,1.,len(D))
            divergence = missed@D
            assert divergence@H+1.e-10>=missed.sum()
            assert np.max(abs(divergence),initial=0)<=6
            if len(D):
                assert np.any(divergence)
        for tag in ['home','shortest']:
            if tag not in row:
                continue
            w = row[tag]
            path = w['homes']
            assert order.travel_chart.pairing()[path[0]]==path[-1]
            for a,b,(e,t) in zip(path[:-1],path[1:],w['edge_write'],strict=True):
                assert sorted([a,b])==pair[e].tolist() and t<len(d.gains) and d.gains[t-1,e]


def test_legal_cycle_control():
    # Start one pass with high stock on the homes around a corner.
    # Preserve each odd surplus. The boundary passes one unit outwards.
    info = packet('L2-8093')[0]
    d = pr.read('L2-8093')
    m = d.mesh
    patch = np.array([0 in f for f in info['faces']],int)
    initial = 2*patch
    coins = np.zeros(len(m.pair),dtype=np.uint8)
    work = initial.copy()
    for ids in m.visits:
        i,j = m.pair[ids].T
        a,b = work[i],work[j]
        coins[ids] = a>b
        work[i] = (a+b)//2+((a+b)%2)*coins[ids]
        work[j] = a+b-work[i]
    layers = [(ids,*m.pair[ids].T,*m.slot[ids].T) for ids in m.visits]
    test = initial.astype(np.uint8)
    c = sphere._pass(test,layers,coins).astype(int)
    k = c[m.pair[:,0],m.slot[:,0]]
    gain = k//3%3-k//27
    np.testing.assert_array_equal(test,work)
    np.testing.assert_array_equal(gain,patch[m.pair[:,1]]-patch[m.pair[:,0]])
    assert np.count_nonzero(gain)>=5 and not (gain@d.C).any()
    assert order.certificate(d.C*order.orientation(d.C),gain) is None


def test_rank_derivatives_and_clock():
    key = 'L2-6093'
    info,_,_,j,_,_,_,B = packet(key)
    directions = doc('order')[key]['directions']
    steps = list(product_rank.path(j[:4],B,directions=directions,quiet=True))
    for idx,e in enumerate(directions):
        u = np.zeros(len(B))
        u[e] = 1.e-5
        def f(z):
            return replay.predict(replay.Source(info,z,j[:4]),0.,other=True)[1]@np.sign(B)/3
        num = (f(u)-f(-u))/(2.e-5)
        exact = np.array([[v/product_rank.Q for v in r[2][idx]] for r in steps])
        np.testing.assert_allclose(num,exact,atol=1.e-8)
    d = pr.read(key)
    p = phase.sites(d)
    for q in [1.,.999,1.001]:
        a,b = phase.slots(p,q)
        i,k = np.nonzero(d.C)
        assert np.min(a[i]-b[k])>0
        if q!=1.:
            x = p[320:800,3]/phase.chart.U
            np.testing.assert_allclose((q**a-1)/(q-1),x,atol=1.e-11)
        for opt in ({'delay':1.},{'sample':'both'},{'sample':'display'}):
            src,_ = replay.record(key,3)
            x = ir.forecast(src,p,q,**opt)
            y = ir.forecast(src,p,q,other=True,**opt)
            np.testing.assert_allclose(x[2],y[2],atol=1.e-10)
            assert np.max(abs(x[2][1]-replay.predict(src,0.)[2][1]))>.01
    assert events.verify(d,.999,end=3)['probability_error']<1.e-10
    data = doc('events')
    for case in data.values():
        assert max(v['probability_error'] for v in case.values())<1.e-6
        scores = [v['log_gain_vs_fair'] for v in case.values()]
        assert max(scores)-min(scores)<1.e-7


def test_incoming_censorship():
    data = doc('inbox')
    assert sum(v[h]['score']['on_time']['n'] for v in data.values() for h in ['0','319'])==9996
    for k,v in data.items():
        assert not v['common']
        for h in ['0','319']:
            r = v[h]
            assert r['prefix_error']<1.e-6 and not r['loops'] and not r['near']
            assert r['rmse']<r['copy_rmse'] and r['score']['delayed']['rival_z']>4
    k = 'L2-9093'
    d = pr.read(k)
    src,_ = replay.record(k,13)
    _,D,_ = cutoff_paths.archive(k)
    ref = replay.predict(src,0.)[0]
    for h in [0,319]:
        seam,take,_ = inbox.select(d,D[h],13,len(d.stock))
        i,j = np.nonzero(take)
        issue = i+seam[j]
        # Perturb every inaccessible gain and pulse at the first issue.
        v = int(issue.min())
        g = np.where(np.arange(1,14)[:,None]+seam<=v,src.gain,-1.)
        z = np.where(seam+1<=v,src.first,1.)
        altered = replace(src,gain=g,first=z)
        controls = replay.predict(altered,0.)[0]
        same = (i[issue==v],j[issue==v])
        np.testing.assert_allclose(controls[same],ref[same],atol=1.e-11)
        assert np.max(abs(controls-ref))>1.e-4
        assert np.all(i+1+seam[j]==issue+1)
        assert 'records' not in inbox.previous(src.info,seam,v,4,z,g).info


def test_local_bytes_and_covariance():
    # Reconcile the two distinct permutations in the local payload.
    k = 'L2-9093'
    info,_,_,j,o,c,z,B = packet(k)
    _,_,(_,blocks,_) = cutoff_paths.archive(k)
    for h in [0,319,*home.separate(info['faces'])]:
        d = home.local(info,blocks[:,h],h)
        edges = home.memory.chart(info)[2][h]
        for x,y in [(d.gain,j),(d.opening,o),(d.close,c)]:
            np.testing.assert_array_equal(x,y[:,edges])
        np.testing.assert_allclose(d.loop@d.force.T,z@B[edges].T/3,atol=1.e-13)
    # Map a basis of independent noise coordinates through the entire filter.
    # This checks serial as well as within-write whitening.
    steps = 6
    zero = np.zeros((steps,3))
    d = replace(d,opening=zero,close=zero,gain=zero,loop=zero)
    def error(y):
        a,b,c = y.reshape(3,steps,3)
        f = replace(d,opening=a*np.sqrt(3),close=b*np.sqrt(3),loop=c*np.sqrt(39/25))
        return np.concatenate([np.linalg.solve(np.linalg.cholesky(S),f.opening[t+1]-x)
                               for t,(x,S) in enumerate(home.stream(f))])
    M = np.array([error(y) for y in np.eye(steps*9)])
    np.testing.assert_allclose(M.T@M,np.eye((steps-1)*3),atol=2.e-14)
    report = doc('home')['L2']
    assert report['both']['response']['interval'][1]<1
    assert report['extra']['response']['interval'][0]<1<report['extra']['response']['interval'][1]
    assert report['union']['reference']['n']==51552


def test_local_radar_contrast():
    from . import impulse_radar as radar
    actual = radar.run()
    assert actual==doc('radar')
    assert min(r['throughout'] for r in actual['clearance'].values())==6671
    # Independent solution in centre radar time. Integrate the scaled
    # displacement so the difference from rest survives binary64.
    from scipy.integrate import solve_ivp
    H = -np.log(.999)
    for key,sign in [('background',1),('changed',-1)]:
        def ode(t,x):
            u,v = x
            return v,sign*H*np.tanh(H*(.001+1.e-16*u))*(1-(v*1.e-16)**2)*1.e16
        solution = solve_ivp(ode,[0.,.0005],[0.,0.],rtol=1.e-10,atol=1.e-12)
        assert solution.success
        assert abs(solution.y[0,-1]*1.e-16-actual['changes'][key])<1.e-26
