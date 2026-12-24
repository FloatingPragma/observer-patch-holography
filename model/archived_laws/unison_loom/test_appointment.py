"""Check the appointments without fitting a trajectory to any measured sign."""
import json

import numpy as np
import pytest
from scipy.optimize import linprog

from . import appointment_chart as chart, appointment_clock as clock
from . import appointment_flight as flight, appointment_growth as growth
from . import load_signal, moment_map, reader
from .test_moments import compare


def saved(name):
    return json.loads((clock.HERE/('appointment_'+name+'.json')).read_bytes())


@pytest.mark.parametrize('method',[chart,clock,flight,growth])
def test_report(method):
    compare(method.collect(),saved(method.__name__.split('_')[-1]))


def test_local_choices():
    for key,r in saved('clock')['cases'].items():
        v = load_signal.Visits(key,True)
        selected = set()
        flips = set()
        for w in range(min(52,v.T)):
            for j,(i,k) in enumerate(v.pair):
                if {v.slot[j][i],v.slot[j][k]}!={0,2}:
                    continue
                u,z,p,q,_ = v.raw[w*v.M+j]
                if (u+z)%2==0 or u==p:
                    continue
                a,b = (i,k) if v.slot[j][i]==0 else (k,i)
                selected.add((w+1,a,b))
                h = next(t for t,d in enumerate(v.slot) if d.get(b)==1)
                assert h<j
                l,m,x,y,win = v.raw[w*v.M+h]
                new = (l+m+1-win)//2
                if new!=x:
                    # No contact at b or a in between these two appointments.
                    assert all(not ({a,b}&set(pair)) for pair in v.pair[h+1:j])
                    before = u if b==i else z
                    assert before==(x if b==v.pair[h][0] else y)
                    assert before!=(new if b==v.pair[h][0] else l+m-new)
                    flips.add((w+1,a,b))
        # Cross-check the published indices against the independent journey table.
        d = clock.travel.prep(key)[-1]
        for group,items in [('travel',selected),('fresh',flips)]:
            assert len(items)==len(r[group])
            assert items=={(x['write'],x['origin'],x['end']) for x in d[r[group]]}
        assert set(r['park'])==set(np.flatnonzero(d['stay']))


def test_phase_enclosure():
    rng = np.random.default_rng(712)
    d,m,n = clock.select('L2-6093')
    d = d[np.r_[m,n]]
    for _ in range(10):
        x = rng.uniform(0,300,size=len(d))
        y = x+rng.uniform(0,8,size=len(d))
        lo,hi = clock.probabilities(d,x,y)
        p = clock.travel.cf.plus(d,np.linspace(x,y,2000))
        assert (p>=lo).all() and (p<=hi).all()
        assert np.max(hi-p.max(axis=0))<2.e-6
        assert np.max(p.min(axis=0)-lo)<2.e-6
    for l,r in [(0,.1),(.501,.515),(6.1,2*np.pi)]:
        table = d.copy()
        table['plus'] = True
        yes,tax = clock.scores(table,l,r,2/3)
        table['plus'] = False
        no,_ = clock.scores(table,l,r,2/3)
        for z in np.linspace(l,r,3):
            for frac in [0.,.3,2/3,.9,1.]:
                p = clock.travel.cf.plus(d,z*(d['age']-1+np.where(d['stay'],1.,frac)))
                expected = p*np.exp(yes)+(1-p)*np.exp(no)
                cap = 1 if frac<=2/3 else np.exp(tax)
                assert np.all(expected<=cap+1.e-11)


def test_overlaps():
    # Maximize the common width in slot units, with real offsets.
    log = saved('chart')
    assert (log['transport_only'],log['winding'])==(42,78)
    for key,r in log['records'].items():
        info = clock.packet(key)[0]
        mesh = reader.layout(info)
        i,j = mesh.pair.T
        e,f = mesh.slot.T
        B = np.eye(mesh.n)[i]-np.eye(mesh.n)[j]
        mat = np.column_stack((np.vstack((B,-B)),np.ones(2*len(i))))
        result = linprog(np.r_[np.zeros(mesh.n),-1.],mat,np.r_[1+f-e,1+e-f],
                         bounds=(None,None),method='highs')
        a,b = r['overlap']['mu']
        assert result.success and abs(-result.fun-(1-a/b))<1.e-8
        offsets = np.array(r['overlap']['slots'])
        assert np.max(abs(offsets[i]-offsets[j]+b*(e-f)))==a
        cycle = r['overlap']['cycle']
        slots = info['partners']
        diff = [slots[v].index(u)-slots[u].index(v)
                for u,v in zip(cycle,cycle[1:]+cycle[:1],strict=True)]
        assert diff==r['overlap']['diff'] and sum(diff)*b==-a*len(cycle)
        if key=='L2-9093':
            for units,n in [(2,42),(4,78)]:
                # One directed cycle certifies every smaller integer impossible.
                for q in range(n):
                    assert sum((1+w)*(12*q+1)//36-units for w in diff)<0
        ticks = np.array(r['offsets'])
        mismatch = abs(36*(ticks[i]-ticks[j])+(12*log['winding']+1)*(e-f))
        assert np.min(12*log['winding']+1-mismatch)>=4*36

def test_geodesics():
    # Integrate coordinate speed and proper rate at fixed conserved momentum.
    nodes,weights = np.polynomial.legendre.leggauss(8)
    log = saved('chart')
    lam = log['period']
    for key,r in log['records'].items():
        info = clock.packet(key)[0]
        mesh = reader.layout(info)
        k = np.array(r['offsets'])
        t = np.arange(info['passes'])[:,None]+chart.itinerary(
            mesh,k,log['winding'],4)[0]+2*lam
        i,j = mesh.pair.T
        pos = moment_map.bearings(info)*r['radius']
        d = np.linalg.norm(pos[i]-pos[j],axis=1)
        for h in [-.001,0.,.001]:
            R = d*np.exp(h*t)
            # b is tanh(rapidity/2). Either choose the momentum at each
            # departure for exact loss or keep its launch value fixed.
            for adjust in [False,True]:
                if adjust and h<0:
                    continue
                if adjust:
                    loss = -np.expm1(-h*lam)/h if h else lam
                    b = loss/R
                else:
                    b = lam/d
                assert (b<1).all()
                v = 2*b/(1+b*b)
                p = 2*b/(1-b*b)
                y = R/v-h*R*R/2
                elapsed = -np.log1p(-2*h*y)/(2*h) if h else y
                assert (elapsed<2*lam).all()
                dist = np.zeros_like(t)
                proper = np.zeros_like(t)
                for node,w in zip(nodes,weights,strict=True):
                    dt = elapsed*(1+node)/2
                    momentum = p*np.exp(-h*dt)
                    rate = np.hypot(1,momentum)
                    dist += w*elapsed/2*(momentum/rate)*np.exp(-h*(t+dt))
                    proper += w*elapsed/2/rate
                assert np.max(abs(dist-d))<1.e-11
                assert np.max(abs(proper-chart.proper(h,t,d,elapsed)))<1.e-10
                target = lam if adjust or not h else -np.log1p(-h*lam*np.exp(h*t))/h
                assert np.max(abs(elapsed-proper-target))<1.e-11
                if adjust:
                    u = r['charts'][int(h>0)]
                    np.testing.assert_allclose(u['travel'],[elapsed.min(),elapsed.max()])
                    # A hand beginning at the sender's reset and ending at
                    # the receiver's sign has the same phase modulo a turn.
                    period = 1+lam*(k[j]-k[i])-(elapsed-proper)
                    np.testing.assert_allclose(np.exp(-1j*clock.TAU*period/lam),
                                               np.exp(-1j*clock.NOMINAL),atol=1.e-9)


def test_sign_bounds():
    data = growth.sample()
    ref,row,t,lam,k,a,z = data
    all_d = []
    for key in clock.KEYS:
        d,times,_ = flight.paths(key)
        all_d.append(d)
        assert all(len(path)==0 if u else len(path)>0
                   for path,u in zip(times,d['stay'],strict=True))
        args = flight.arguments(times)
        lower = saved('flight')['cases'][key]['refitted']['lower']
        for c in [.26,.78,.98,1.,1.25]:
            direct = flight.ratio(d,args,lam,c,0.)
            assert direct>=lower-1.e-9
            for offset in [-.001,.001]:
                assert direct>=flight.ratio(d,args,lam,c+offset,.001)
    full = np.concatenate(all_d)
    q = clock.travel.cf.plus(full,clock.NOMINAL*full['age'])
    assert abs(ref-np.log(np.where(full['plus'],q,1-q)).sum())<1.e-8
    for h,c in [(-.00075,1.01),(0.,1.),(.00055,.991),(.00095,.31)]:
        low,_ = growth.box(data,h,c,.00001,.001)
        for a1 in [-1,0,1]:
            for a2 in [-1,0,1]:
                arg = (row,np.exp((h+a1*.00001)*t))
                angle = flight.phase(full,arg,lam,c+a2*.001,h+a1*.00001)[0]
                p = clock.travel.cf.plus(full,angle)
                direct = ref-np.log(np.where(full['plus'],p,1-p)).sum()
                assert direct>=low-1.e-9
    y = saved('growth')
    assert -.00056<y['negative']['limit']<0<y['positive']['limit']<.00047

def test_cell_bounds_are_for_fixed_scores():
    # A partition can be refined after seeing the data only if the score
    # being bounded at each true rate is independent of the partition.
    d,m,n = clock.select('L2-8093')
    d = d[np.r_[m,n]]
    for bound in [2/3,.82]:
        for lo,hi in [(.001,.1),(.5057,.5058),(.50,.53),(6.1,clock.TAU)]:
            value,tax = clock.scores(d,lo,hi,bound)
            for x in np.linspace(lo,hi,21):
                at,penalty = clock.scores(d,x,x,bound)
                assert np.all(value<=at+1.e-11)
                assert np.all(tax>=penalty-1.e-9)


def test_replay():
    from . import appointment_view
    html = appointment_view.render()
    logged = saved('clock')['cases']
    rows = json.JSONDecoder().raw_decode(html.split('const data=',1)[1])[0]
    for key,r in rows.items():
        assert len(r)==len(logged[key]['travel'])
        assert sum(x[-1] for x in r)==len(logged[key]['fresh'])
