"""Cross-check continuous phase bounds, proper separations and static forecasts."""
import json
from math import log

import numpy as np
import pytest
from scipy.integrate import quad

from . import rim_pairs as pairs, rim_range as rr, rim_static as static
from . import clock_fit,return_clock
from .remote_trips import HERE,KEYS,Visits
from .latency import packet


def load(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


def dual(d,cap,theta):
    # For every lambda >= 0 the log likelihood on the simplex is bounded by
    # lambda*cap + sum_j sup(log p_j - lambda*phi_j).
    # A Lipschitz bound for p over uniform intervals is independent of
    # the extrema and integer allocation used in the main calculation.
    rates = np.r_[0.,np.geomspace(.015,48,36)]
    g = np.linspace(0,cap,513)
    mid = (g[1:]+g[:-1])/2
    p = d['offset'][:,None]+(d['cross'][:,None]*np.exp(-1j*mid)).real
    p = np.where(d['plus'][:,None],p,1-p)
    high = np.log(p+np.abs(d['cross'])[:,None]*g[1]/2+1.e-13)
    penalties = rates[:,None]*g[None,:-1]
    bounds = np.stack([(high-z).max(axis=1) for z in penalties])
    score = clock_fit.score(d,theta)
    for b in np.unique(d['origin']):
        score -= np.min(rates*cap+bounds[:,d['origin']==b].sum(axis=1))
    return score


@pytest.fixture(scope='module')
def inputs():
    doc = load('rim_range')
    panels = {}
    for k in KEYS:
        info,*_ = packet(k)
        b = Visits(k)
        early = list(rr.delayed(info,b))
        extension = list(pairs.extended(info,b))
        data = return_clock.read(k,doc['theta'])[0]
        panels[k] = (info,b,data,early,extension)
    return doc,panels


def test_rates(inputs):
    doc,panels = inputs
    theta = doc['theta']
    for label in ['next','four']:
        for legs in [1,2]:
            x = [rr.clocks(b[2],doc['records'][k][label]['events'],b[1].T,legs)
                 for k,b in panels.items()]
            for bits in [1,.5]:
                row = doc['scores'][f'{label}_{legs}_{bits}']
                limit = rr.cap(bits,legs)*rr.FACTOR
                for name,subset in [('all',x),('stay',[v[v['stay']] for v in x]),
                                    ('long',[v[v['age']>=2] for v in x])]:
                    for m,tag in [(False,'positive'),(True,'either')]:
                        saved = row[name][tag]
                        assert rr.score(subset,theta,limit,m)==pytest.approx(saved,abs=1.e-4)
                        assert saved['joint']>=saved['separate']-1.e-8
            if legs==2:
                assert sum(dual(v,limit,theta) for v in x)>(55 if label=='next' else 5)


def test_trips(inputs):
    doc,panels = inputs
    table = load('rim_pairs')
    for label in ['original','extended']:
        for legs in [1,2]:
            ds = []
            for key,(_,_,d,early,extension) in panels.items():
                rows = list(pairs.combine(early,early if label=='original' else extension,legs))
                keep = pairs.select(rows)
                ds.append(pairs.signs(d,keep))
                assert table[label+str(legs)]['runs'][key]==dict(count=len(rows),pairs=keep)
                for v in keep:
                    assert v['early']['C']==v['late']['D']
                    assert v['early']['D']==v['late']['C']
                    assert v['late']['w']>=v['early']['w']+2
                    if legs==2:
                        assert v['back']['w']>=v['late']['w']+2
                        assert v['back']['C']==v['early']['C'] and v['back']['D']==v['early']['D']
            saved = table[label+str(legs)]
            scores = pairs.evaluate(ds,saved['runs'],legs,doc['theta'])
            for bits in ['1','0.5']:
                for sample,row in scores['comparisons'][bits]['scores'].items():
                    for m in ['positive','either']:
                        assert row[m]==pytest.approx(saved['comparisons'][bits]['scores'][sample][m],abs=.0001)
            if label=='extended':
                assert sum(dual(d,rr.cap(1,legs)*rr.FACTOR,doc['theta']) for d in ds)>20
    assert table['original2']['comparisons']['1']['scores']['all']['positive']['joint']<1


def test_exact_cells_and_budget(inputs):
    doc,panels = inputs
    d = panels[KEYS[0]][2][:120]
    phase = rr.cap(1,2)*rr.FACTOR
    for m in [False,True]:
        cells = rr.phase_cells(d,phase,m,16)
        for i in range(16):
            angles = np.linspace(i*phase/16,(i+1)*phase/16,257)
            if m:
                angles = np.r_[angles,-angles]
            val = np.array([clock_fit.plus(d,t) for t in angles])
            peak = np.where(d['plus'],val.max(axis=0),1-val.min(axis=0))
            assert np.all(np.exp(cells[:,i])>=peak-1.e-13)
            assert max(np.exp(cells[:,i])-peak)<1.e-8
        # Exhaust all allocations for a three-sign sample with a small budget.
        optimum = max(cells[0,i]+cells[1,j]+cells[2,k] for i in range(16)
                      for j in range(16) for k in range(16) if i+j+k<=16)
        assert rr.allocate(cells[:3])==pytest.approx(optimum)
    for k in ['planck','matched']:
        rate = rr.PLANCK if k=='planck' else doc['theta']/rr.FACTOR
        for kind in ['next','four']:
            for legs in [1,2]:
                for key,r in doc['records'].items():
                    durations = [r['T']-legs*(len(e['path'])-1)-e['w'] for e in r[kind]['events']]
                    # Independent computation by the remaining optical radius.
                    forbidden = sum((1/np.sqrt(rr.BITS))*legs>=np.exp(-rate*t) for t in durations if t>=0)
                    assert forbidden==doc['scenarios'][f'{k}_{kind}_{legs}_1']['records'][key]['excluded']


def test_stationary(inputs):
    result,panels = inputs
    doc = load('rim_static')
    for k,(info,_,d,_,_) in panels.items():
        for case,p in doc['runs'][k].items():
            dim = int(case[0])
            labels = np.array(p['colours'])
            z = static.points(labels,dim)
            assert np.linalg.matrix_rank(z)==dim
            assert np.linalg.norm(z[0])==0
            q = np.cos(np.arcsin(np.linalg.norm(z,axis=1)))
            assert min(q)==pytest.approx(p['minimum_rate'])
            edges = [(i,j) for i,row in enumerate(info['neighbors']) for j in row]
            if case.endswith('all'):
                edges.extend((a,b) for a,_,_,b in rr.gate.rows(info['partners']))
            a,b = np.array(edges).T
            arc = 2*np.arcsin(np.sqrt(np.sum((z[a]-z[b])**2,axis=1)+(q[a]-q[b])**2)/2)
            assert min(np.sin(arc))==pytest.approx(p['static_min'])
            assert min(np.sin(arc))**2*rr.BITS>=1.
            # Direct quadrature along straight segments in projective coordinates,
            # including a segment of maximum optical length.
            dist = np.linalg.norm(z[:,None,:]-z[None,:,:],axis=2)
            length = 2*np.arcsinh(np.sqrt((dist**2+(q[:,None]-q[None,:])**2).clip(0)/
                                           (4*np.outer(q,q))))
            assert length.max()==pytest.approx(p['optical_max'])
            i,j = np.unravel_index(length.argmax(),length.shape)
            v = z[j]-z[i]
            def ds(t):
                r = z[i]+t*v
                h = 1-r@r
                return np.sqrt(v@v/h+(r@v/h)**2)
            assert quad(ds,0.,1.)[0]==pytest.approx(p['optical_max'])
            assert length.max()*p['rounds']<doc['gamma']
            assert p['margin']>0
            computed,geometry = static.geometry(info,dim,case.endswith('all'))
            np.testing.assert_allclose(q,computed)
            assert geometry['colours']==p['colours']
            for tag,x in [('all',d),('fixed',d[(d['write']==1)|d['stay']])]:
                score = sum(log(clock_fit.plus(y,t) if y['plus'] else 1-clock_fit.plus(y,t))
                            for y,t in zip(x,result['theta']*x['age']*q[x['origin']],strict=True))
                assert score-clock_fit.score(x,result['theta'])==pytest.approx(p[tag]['static_over_flat'],abs=.0001)


def test_expansion(inputs):
    # Change charts. A static-patch null ray joins two points in the spatially
    # flat slicing when their comoving distance equals the conformal interval.
    from . import rim_growth as growth
    import math

    calibration,panels = inputs
    doc = load('rim_growth')
    base = load('rim_static')
    gamma = doc['gamma']
    assert gamma==pytest.approx(2*math.pi*calibration['theta']/log(3))
    for key,(info,_,d,_,_) in panels.items():
        for dim,x in doc['records'][key].items():
            placement = base['runs'][key][dim+'_all']
            rays = growth.rays(np.array(placement['colours']),int(dim))
            assert np.linalg.matrix_rank(rays-rays[0])==int(dim)
            assert np.max(abs(np.linalg.norm(rays,axis=1)-1))<1.e-14
            assert x['receiver'] in info['neighbors'][0]
            assert x['cosine']==pytest.approx(rays[0]@rays[x['receiver']])
            assert x['signs']==len(d)
            calc = growth.panel(info,d,int(dim),doc['theta'],placement)
            for label,pair in calc.pop('radar').items():
                assert pair==pytest.approx(x['radar'][label],abs=1.e-9)
            assert calc==pytest.approx({k:v for k,v in x.items() if k!='radar'},abs=1.e-5)
            r = x['initial_radius']
            t = info['passes']
            assert x['min_growth']>1.005 and x['min_radius']**2*rr.BITS>1
            for label,values in x['radar'].items():
                curved = label.startswith('de_sitter')
                v = x['slope'] if label.endswith('growing') else 0.
                if v:
                    assert values[1]/values[0]>=x['min_growth']
                else:
                    assert abs(values[1]-values[0])<1.e-11
                def light(s,h):
                    a,b = r+v*s,r+v*(s+h)
                    if curved:
                        def planar_derivative(z):
                            radius = r+v*z
                            f = 1-radius**2
                            return (np.sqrt(f+v*v)-radius*v)/f
                        tdiff = quad(planar_derivative,s,s+h)[0]
                        scale = np.exp(-tdiff)
                        distance = np.linalg.norm(a*rays[0]-scale*b*rays[x['receiver']])
                        return 1-scale-distance
                    distance = np.linalg.norm(a*rays[0]-b*rays[x['receiver']])
                    return np.hypot(1,v)*h-distance

                for i,start in enumerate([0.,(t-1)*gamma]):
                    current = start
                    for _ in range(2):
                        low,high = 0.,x['max_delay']
                        assert light(current,low)<0<light(current,high)
                        for _ in range(44):
                            mid = (low+high)/2
                            if light(current,mid)>0:
                                high = mid
                            else:
                                low = mid
                        current += mid
                    assert (current-start)/2==pytest.approx(values[i],abs=1.e-10)
                # Proper time is the parameter, including between write ends.
                s = np.arange(1,t+1)*gamma
                f = 1-curved*(r+v*s)**2
                speed = np.hypot(np.sqrt(f),v)/f
                rate = np.sqrt(f*speed**2-v**2/f)
                intervals = np.r_[0.,np.cumsum(gamma*rate)]
                z = d['write']
                phi = rr.FACTOR*(intervals[z]-intervals[z-d['age']])
                p = clock_fit.plus(d,phi)
                np.testing.assert_allclose(p,clock_fit.plus(d,d['age']*doc['theta']),atol=1.e-12,rtol=0.)
