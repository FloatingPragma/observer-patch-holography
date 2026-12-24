"""Controls independent of the two profile searches."""
from dataclasses import replace
from itertools import product
import json
from math import factorial

import numpy as np

from . import product_clock as pc, product_replay as sim, product_rank as rank


def saved(stem):
    return json.loads((pc.HERE/f'product_{stem}.json').read_bytes())


def test_analytic_enclosures_and_tangents():
    doc = saved('rank')
    assert sum(x['writes'] for x in doc.values())==420
    assert sum(len(x['pairs']) for x in doc.values())==412
    assert min(x['min_rank_bits'] for x in doc.values())>=230
    assert factorial(rank.N+1)*8**(rank.N+1)>rank.Q
    # Independent, direct variation of the matrix links, including both blocks.
    for key in ['L1-7092','L2-6093']:
        info,tape,signs,gain,o,c,z,B = pc.packet(key)
        t = 6
        C = np.sign(B)
        records = list(rank.path(gain[:t],B))
        assert [v['pair'] for v,*_ in records][:-1]==doc[key]['pairs'][:t-1]
        def check(u):
            src = sim.Source(info,u,gain[:t])
            _,e,loop = sim.predict(src,0.,other=True)
            field = (2*loop[:,:,1]-3*loop[:,:,3])/5
            return np.stack([e@C/3,field@B.T@C/9])
        for i,col in enumerate(doc[key]['directions']):
            h = np.zeros(len(C))
            h[col] = 1.e-5
            delta = (check(h)-check(-h))/(2.e-5)
            approx = np.array([[[a/rank.Q for a in row] for row in part]
                               for part in [[v[2][i] for v in records],[v[3][i+1] for v in records]]])
            np.testing.assert_allclose(approx,delta,atol=2.e-8)
        angles = [v[1][0] for v in records]
        for q in angles:
            for denominator in (2,3):
                x = np.array(q,dtype=float)/rank.Q/denominator
                z = np.array([complex(a/rank.Q,b/rank.Q) for a,b,_ in
                              (rank.trig(a,denominator) for a in q)])
                np.testing.assert_allclose(z,np.exp(1j*x),atol=2.e-15)


def exact_turn(p,d):
    x = np.sin((d-1/3)*p.slope)*p.weight
    y = np.imag(np.exp(1j*d*p.x)*p.y)
    z = (x*y).sum(1)/36
    return z-np.logaddexp(z,-z)+np.log(2.)


def test_product_bounds_contain_exact_scores():
    p = pc.panel('L2-8093',n=24)
    cells = 100
    turn = pc.turn_rows(p,cells)
    for d in np.linspace(0.,1.,331):
        z = exact_turn(p,d)
        assert np.all(z>=turn[:,min(cells-1,int(d*cells))]-1.e-9)
    a = pc.cost(p.kick.T,turn,.02)
    for i,obs in enumerate(p.kick.T):
        for d in [.01,.146,.34,.73,.967]:
            z = exact_turn(p,d)[i]
            b = np.geomspace(.0001,100,135)
            A,B,V,U,W = obs
            Z = (A-b*B)/np.sqrt(V+U*b*b)
            shift = (1/3-b)*W/2/np.sqrt(V+U*b*b)
            val = np.logaddexp(shift*Z-shift**2/2,z)-np.log(2.)
            indices = np.searchsorted(np.arange(-100,101)*.02,np.log(9*b*d))
            assert np.all(val>=a[i,indices]-1.e-7)
    # The unconstrained turn reads a symmetric signed variable at the
    # true phase. The correct reference shift gives zero for every input.
    np.testing.assert_allclose(exact_turn(p,1/3),0.,atol=1.e-15)
    np.testing.assert_allclose(pc.kick_log(p.kick,1/3),0.,atol=1.e-15)


def test_dynamic_relaxation_and_infinite_tails():
    rng = np.random.default_rng(204)
    for g in (0.,.011,.03,.13,3.):
        a = rng.normal(size=(4,6))
        for sign in (-1,1):
            values = pc.lower(a,.02,g,sign)
            costs = a if sign==1 else a[:,::-1]
            best = np.full(21,np.inf)
            w = np.arange(21)/20
            for path in product(range(6),repeat=4):
                if all(j==0 or i==5 or (i+1-j)*.02>=2*g-1.e-9
                       for i,j in zip(path,path[1:])):
                    z = costs[np.arange(4),path]
                    best = np.minimum(best,w*z[::2].sum()+(1-w)*z[1::2].sum())
            np.testing.assert_allclose(values,best,atol=1.e-12)


def test_flexible_clock():
    doc = saved('clock')['L2']
    keys = [pc.pr.name(l,b) for l,b in pc.pr.BOOKINGS if l==2]
    ps = [pc.panel(k) for k in keys]
    t = pc.cost(*pc.stack(ps,[pc.turn_rows(p,1024) for p in ps]),step=.005)
    out = pc.summary([t],.005)
    for label,record in out['tests'].items():
        np.testing.assert_allclose(record['lower_log'],doc['joint']['tests'][label]['lower_log'],
                                   rtol=1.e-5,atol=2.e-4)
    assert out['tests']['trial']['lower_log']>pc.LIMIT
    assert out['tests']['steady']['lower_log']<0
    assert out['tests']['slow']['lower_log']<0
    for mode in ('larger','meters','separate','shorter','through24'):
        assert doc[mode]['tests']['trial']['lower_log']<pc.LIMIT
    assert doc['separate']['tests']['direct']['lower_log']>pc.LIMIT


def test_projection_uses_no_electric_or_loop_outcome(monkeypatch):
    key = 'L1-6092'
    d = pc.panel(key)
    info,tape,signs,j,o,c,z,B = pc.packet(key)
    x = (tape['lo']-tape['hi'])/2
    # Preserve all contrasts, transfers and trigger masks.
    tape.update(lo=x,hi=-x)
    tape['rate'].fill(-44.)
    monkeypatch.setattr(pc,'packet',lambda _:(info,tape,signs,j,o+8,c*4,z-6,B))
    d2 = pc.panel(key)
    np.testing.assert_array_equal(d.weight,d2.weight)
    np.testing.assert_array_equal(d.slope,d2.slope)
    np.testing.assert_array_equal(d.kick[2:],d2.kick[2:])
    assert np.max(abs(d.y-d2.y))>10.
    assert np.max(abs(d.kick[:2]-d2.kick[:2]))>10.


def test_two_integrators_and_private_outcomes():
    book = saved('replay')
    assert len(book)==31
    key = 'L2-7093'
    data,y = sim.record(key)
    ref = sim.predict(data,0.)
    assert max(max(v['check'].values()) for v in book.values())<1.e-5
    for name,params in sim.designs():
        if name not in ['0.0001/0','1e-06/-1','1e-06/1','bits16']:
            continue
        p = sim.predict(data,**params)
        alt = sim.predict(data,other=True,**params)
        for a,b in zip(p,alt,strict=True):
            np.testing.assert_allclose(a,b,atol=1.e-5)
        loss = sum(np.sum((a-b)**2) for a,b in zip(p,y,strict=True))
        base = sum(np.sum((a-b)**2) for a,b in zip(ref,y,strict=True))
        np.testing.assert_allclose((loss-base)/6,book[name]['individual'][key]['nats'],
                                   rtol=.002,atol=.1)
    # Temporal locality of the algorithm, conditional on recorded gains.
    changed = data.gain.copy()
    changed[20:] = 0
    other = sim.predict(replace(data,gain=changed),0.)
    for x,z in zip(ref,other,strict=True):
        np.testing.assert_array_equal(x[:20],z[:20])
    for share in (-1.,0.,1.):
        b,d = sim.rates(60,.01,share)
        np.testing.assert_allclose(b*d,np.exp(-.02*np.arange(60))/9)
