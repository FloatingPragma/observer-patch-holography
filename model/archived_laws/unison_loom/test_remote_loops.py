"""Independent order, release, timing and detector checks on settled deliveries."""
from collections import deque
from itertools import product
import json
import numpy as np
import pytest

from ..chime import sphere
from ..unison.candidate import appointments
from . import contact_cone as cone, remote_loops, loop_timing, repeated, reader, reach
from .latency import packet
from .remote_trips import HERE, KEYS, Visits, pulse, exact


def filed(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


def replay(info,tape,observed,rows):
    """Redo every contact of the alternative, with the simulator's other ordering."""
    visits,pairs,order,*_ = appointments(info)
    layers = sphere._layers(pairs,visits,False)
    coin = (tape['lo']>tape['hi']).astype(np.uint8)
    expected = observed.copy()
    for row in rows:
        start,e = row['launch']
        coin[start-1,e] ^= 1
        for t,edge,x in pulse(row):
            expected[t,edge] += (-1 if row['sent'] else 1)*x
    mesh = reader.layout(info)
    loads = np.array(info['initial_loads'],np.uint8)
    for t,draws in enumerate(coin):
        code = sphere._pass(loads,layers,draws[order]).astype(int)
        left = code[mesh.pair[:,0],mesh.slot[:,0]]
        assert np.array_equal(left//3%3-left//27,expected[t])
        assert (0 in loads and 2 in loads)==(t+1<len(observed))
    np.testing.assert_array_equal(loads,info['final_loads'])
    return expected


def lags(mesh,seam):
    """Minimum number of local slot wraps, with zero-cost steps within a write."""
    incident = np.empty((mesh.n,3),int)
    for i in [0,1]:
        incident[mesh.pair[:,i],mesh.slot[:,i]] = np.arange(len(mesh.pair))
    cost = [mesh.n]*len(mesh.pair)
    cost[seam] = 0
    ready = deque([seam])
    while ready:
        e = ready.popleft()
        for a,s in zip(mesh.pair[e],mesh.slot[e],strict=True):
            j = incident[a,(s+1)%3]
            step = int(s==2)
            if cost[e]+step<cost[j]:
                cost[j] = cost[e]+step
                (ready.append if step else ready.appendleft)(j)
    return np.array(cost)[incident].min(axis=1)


def test_chains_and_limits():
    for key in KEYS:
        info,*_ = packet(key)
        mesh = reader.layout(info)
        book = Visits(key,True)
        rows = filed('repeated')['runs'][key]['times']
        for e in [cone.SEAM]+[x['edge'] for x in rows]:
            delay = lags(mesh,e)
            routes = cone.paths(book,e)
            assert [routes[x][-1][0] for x in range(mesh.n)]==delay.tolist()
            for x,path in routes.items():
                assert path[0]==(0,e) and x in mesh.pair[path[-1][1]]
                for (w,i),(t,j) in zip(path[:-1],path[1:],strict=True):
                    home, = set(mesh.pair[i])&set(mesh.pair[j])
                    assert 3*w+info['partners'][home].index(int(mesh.pair[i].sum()-home)) < (
                           3*t+info['partners'][home].index(int(mesh.pair[j].sum()-home)))
    for g in [15,17,24,46]:
        for k in [1,2]:
            h = cone.bound(g,k)
            assert np.exp(-h*g)+np.exp(-h*k)==pytest.approx(1.)
            assert 0<h<cone.GAMMA
            # A small separation and a dark interval permit both arrivals.
            a,b = np.exp(-cone.GAMMA*np.array([k,g]))
            r = b*(1-a)/2
            assert 0<r<min(1-a,b-b*a)
    with pytest.raises(ValueError):
        cone.bound(0,1)


@pytest.mark.parametrize('key',KEYS)
def test_legal_releases(key):
    info,tape,_,j,_,_,_,B = packet(key)
    book = Visits(key,True)
    trips,truth,valid = exact(book)
    saved = filed('remote_loops')['runs'][key]
    assert [r['launch'] for r in trips]==saved['launches']
    assert (truth,valid)==(saved['truth'],saved['valid'])
    for w in range(1<<len(trips)):
        replay(info,tape,j,[r for i,r in enumerate(trips) if (w^truth)>>i&1])
    pairs,truth,valid = repeated.choices(book)
    case = filed('repeated')['runs'][key]
    assert valid==case['valid']==list(range(16)) and truth==case['truth']
    assert repeated.addresses(pairs)==[[t['edge'],t['first'],t['later']] for t in case['times']]
    stations,masks = repeated.receivers(info,book,B,pairs)
    assert stations==case['stations']
    assert np.flatnonzero(masks['home_zero']).tolist()==case['local']
    assert set(case['local'])<=set(info['faces'][0])
    for a,b in pairs:
        replay(info,tape,j,[a])
        replay(info,tape,j,[a,b])
    T = case['stop']
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    scores = {name:[] for name in case['tests']}
    d,earliest = remote_loops.support(B,[b for _,b in pairs],T)
    for w in valid:
        changes = [b for i,(_,b) in enumerate(pairs) if (w^truth)>>i&1]
        gains = replay(info,tape,j,changes)
        pred = reach.independent(info,z,gains[:T])
        resid = np.sum((tape['rate'][:T]-pred)**2,axis=2)
        for name,group in dict(**masks,before=masks['main']).items():
            assert np.all(d[group]>=2)
            time = np.arange(T)[:,None]
            use = group&(time<earliest if name=='before' else time>=case['start']-1)
            assert use.sum()==case['tests'][name]['n']
            scores[name].append(-resid[use].sum()/6)
    for name,values in scores.items():
        np.testing.assert_allclose(np.array(values)-values[0],case['tests'][name]['scores'],
                                   atol=2.e-4,rtol=1.e-6)


def test_joint_ranks():
    data = filed('repeated')
    for label,total in data['total'].items():
        margins = []
        for run in data['runs'].values():
            v = run['tests'][label]['scores']
            margins.append([x-v[run['truth']] for x in v])
        joint = np.array([sum(x) for x in product(*margins)])
        assert len(joint)==total['choices']==65536
        assert sum(joint>=-1.e-8)==total['rank']
        assert repeated.rank(data['runs'],label)==total
    assert data['total']['before']['p']==1.
    assert data['total']['main']['rank']==55
    assert data['total']['home_zero']['rank']==28704
    assert data['total']['home_zero']['n']==99
    assert data['total']['every']['p']>.1


def test_trips():
    data = remote_loops.run()
    saved = filed('remote_loops')
    for label,v in data['total'].items():
        old = saved['total'][label]
        for k in ['rank','readings','choices']:
            assert v[k]==old[k]
        for k in ['omit','delay']:
            if old[k]:
                assert v[k]==pytest.approx(old[k],rel=1.e-4,abs=1.e-4)
    assert data['omit_singleton']['after']['rank']==1
    assert data['total']['through']['rank']==8


def test_time_readings():
    data = loop_timing.run()
    saved = filed('loop_timing')
    for k,v in data['totals'].items():
        assert v==pytest.approx(saved['totals'][k],rel=1.e-5)
    for k,r in data['arrivals'].items():
        for field in ['groups','rings','corners']:
            if field in r:
                for i in (r[field] if field=='groups' else range(len(r[field]))):
                    v = r[field][i]
                    other = saved['arrivals'][k][field][i]
                    assert v['first']==other['first']
                    assert v['final']==pytest.approx(other['final'],abs=1.e-3)
    latest = cone.run()
    old = filed('contact_cone')
    assert json.loads(json.dumps(latest['stations']))==old['stations']
    for t in ['earlier','later']:
        for test,s in latest[t]['tests'].items():
            for label,v in s.items():
                prior = old[t]['tests'][test][label]
                assert v['first']==prior['first']
                assert v['final']==pytest.approx(prior['final'],abs=1.e-3)


def test_clocks_and_every_partition():
    from . import clock_partition, repeated_clock, clock_fit as cf
    data = repeated_clock.run()
    old = filed('repeated_clock')
    check = clock_partition.run()
    loops = filed('repeated')['runs']
    for label in ['stationary','between']:
        assert data[label]['pool']['slow_margin']==pytest.approx(old[label]['pool']['slow_margin'])
        scores = []
        for key,case in loops.items():
            x = data[label]['panels'][key]
            p = check[label]['spheres'][key]
            v = np.exp(np.array(case['tests']['main']['scores']))
            bits = np.array([(i>>np.arange(4))&1 for i in range(16)])
            contributions = []
            for i,entry in enumerate(p['partitions']):
                keep = np.all((bits-bits[case['truth']])*bits[i]==0,axis=1)
                # For each fixed slow word, average the normalized fast-word score.
                assert np.mean(v[keep]/np.mean(v[keep]))==pytest.approx(1.)
                likelihood = v[case['truth']]/np.mean(v[keep])
                for home in entry['slow']:
                    likelihood *= np.exp(x['homes'][str(home)]['slow_margin'])
                assert np.log(likelihood)==pytest.approx(entry['combined'],abs=1.e-6)
                contributions.append(np.log(likelihood))
            scores.append(contributions)
            rows = cf.observations(key,filed('manifest'),stop=52)
            for home,r in x['homes'].items():
                h = rows[rows['origin']==int(home)]
                if label=='between':
                    t, = [t for t in case['times'] if t['home']==int(home)]
                    h = h[(h['write']-h['age']>=t['first'])&(h['write']<=t['later'])]
                assert len(h)==r['n']
                direct = max(cf.score(h,z) for z in np.linspace(0,r['threshold'],120))
                assert cf.score(h,data['frozen'])-direct>=r['slow_margin']-1.e-8
        assert min(sum(x) for x in product(*scores))==pytest.approx(check[label]['by_source']['log_e'])
        assert check[label]['by_source']['tail']>.1
        for name in ['by_source','by_sphere','common']:
            assert check[label][name]==pytest.approx(filed('clock_partition')[label][name])
