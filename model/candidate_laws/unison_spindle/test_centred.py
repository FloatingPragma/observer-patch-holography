"""Cross-check the public order, clock, withheld readings and geometric alternatives."""
from hashlib import sha256
import json
import numpy as np
import pytest
from scipy.special import expit

from . import centred_order as order, centred_depth as depth, field_transfer as field
from . import growing_view as view, spread
from .clock import HERE
from .test_thermal import saved


def test_every_seal():
    rows = order.report()
    assert rows == saved('centred_order')
    assert len(rows) == 49 and sum(r['homes'] for r in rows.values()) == 23240
    for n in (20,80,320,1280):
        assert len({r['graph'] for r in rows.values() if r['homes']==n}) == 1


def test_four_points():
    for row in saved('centred_order').values():
        cert = row['obstruction']
        path = next(p for p in row['files'] if p.endswith('/home.json'))
        base = order.SUPPORT if path.startswith('unison_rise/') else order.LAWS
        log = json.loads((base/path).read_bytes())
        nodes = cert['cycle']
        assert len(set(nodes)) == 4
        T = row['writes']
        # Start a separate finite propagation from each origin. Only test lags
        # that actually occur, even when the diameter exceeds the stop length.
        for h, d in zip(nodes, cert['distances'], strict=True):
            seen = {h}
            for lag in range(min(T, max(d))+1):
                assert [x in seen for x in nodes] == [gap <= lag for gap in d]
                seen = seen | {j for i in seen for j in log['neighbors'][i]}
        d = np.array(cert['distances'])
        sides = [d[i,(i+1)%4] for i in range(4)]
        assert max(sides) <= T
        hi = sum(x*x for x in sides)
        lo = sum(min(T, x-1)**2 for x in (d[0,2],d[1,3]))
        assert lo >= hi and lo-hi == cert['gap']
        if row['homes']==320:
            assert 81*lo > 121*hi


def test_exact_order_and_missing_records():
    path = order.LAWS/'unison'/'records'/'0'
    log, data, book = order.open_history('unison',path)
    packets = list(order.observer.packets(log,data,book))
    graph = order.packet_graph(list(reversed(packets)))
    d = order.ranges(graph)
    size = len(d)
    T = log['passes']
    above = np.zeros((size*(T+1),)*2, bool)
    for t in range(1,T+1):
        for i, nbr in enumerate(log['neighbors']):
            now = t*size+i
            for j in [i]+nbr:
                past = (t-1)*size+j
                above[now,past] = True
                above[now] |= above[past]
    assert above.sum() == order.pairs(d,T)
    for i, row in enumerate(above):
        np.testing.assert_array_equal(row.reshape(T+1,size),
                                      (i//size-np.arange(T+1)[:,None] >= np.maximum(d[i%size],1)))
    # Wrong receipts can have every origin at the end, yet still fail the seal.
    root = sha256(book['active_root'].tobytes()).hexdigest()
    d[0,1],d[0,2] = d[0,2],d[0,1]
    with pytest.raises(ValueError, match='wrong sealed packet set'):
        order.consensus.seals(d,T,root,book)
    packets[0]['lo'] = packets[0]['lo'].copy()
    packets[0]['lo'][0,0] += 1
    with pytest.raises(ValueError, match='unmatched'):
        order.packet_graph(packets)


def test_field_without_answers():
    key = 'L2-106093'
    path = HERE/'clock_replica'
    manifest = json.loads((path/'manifest.json').read_bytes())
    info,tape,_ = view.clock_trial.read(path,key,manifest[key])
    x, data, _ = field.prepare(info,tape['lo'][0]-tape['hi'][0])
    observed = field.projected(tape,x)
    # Score the whole classical prediction from the direct, driven update.
    k = x['k'][:8]
    q = data['x0'][:8].copy()
    p = np.zeros_like(q)
    prediction = []
    for j,m in zip(data['j'],data['m'],strict=True):
        g = k*q+m[:8]
        p_next = p+j[:8]-field.kg.H*k*g
        prediction.extend([p,g,p_next])
        p = p_next
        q += field.kg.H*p
    variance = np.tile(np.stack([np.ones(8), x['alpha'][:8], np.ones(8)]), (len(data['j']),1))*3
    chi = np.sum((observed[:,:8]-prediction)**2/variance)
    case = saved('field_transfer')['histories'][key]['whole_low']
    assert chi == pytest.approx(case['classical']['chi2'])
    tape['rate'][:] = tape['close'][:] = np.nan
    tape['lo'][1:] = tape['hi'][1:] = np.nan
    _, other, _ = field.prepare(info,tape['lo'][0]-tape['hi'][0])
    for name in data:
        np.testing.assert_array_equal(data[name], other[name])
    assert np.isnan(field.projected(tape,x)[1:]).all()


def test_original_and_new_bands():
    data = saved('field_transfer')
    original = json.loads((field.kg.HERE/'relativity.json').read_bytes())
    early = data['groups']['fit']['early_low']['field']
    assert early['chi2'] == pytest.approx(original['groups']['all_low']['low']['kg']['chi2'])
    for key,d in data['histories'].items():
        assert d['whole_low']['field']['n'] == 24*d['writes']
        assert d['numerical']['oscillator'] < 1.e-7
    assert data['groups']['check']['whole_low']['field']['n'] == 14808


def test_radial_forecast_from_own_reports():
    key = 'L2-106093'
    base = HERE/'clock_replica'
    manifest = json.loads((base/'manifest.json').read_bytes())
    info,tape,_ = view.clock_trial.read(base,key,manifest[key])
    incidence = depth.carrier.oriented(info)[0]
    unit = spread.unit(depth.carrier.spatial(incidence)[0])
    events, p = spread.measurements(info,tape,unit)
    check = saved('centred_depth')
    # Independently rebuild radii by successive hints in the public imports.
    for h in (0,319):
        use = np.isin(p.meter%162,info['faces'][h])
        known = {h}
        r = np.full(162,np.inf)
        for step in range(24):
            ids = np.ravel([info['faces'][i] for i in known])
            r[ids] = np.minimum(r[ids], step+.5)
            known |= {j for i in known for j in info['neighbors'][i]}
        s = unit-unit[info['faces'][h]].mean(axis=0)
        x = (s/np.linalg.norm(s,axis=1,keepdims=True))*r[:,None]*2/23
        edges = np.nonzero(incidence)[1].reshape(-1,2)
        sources = edges[np.asarray(events)[:,1]][p.launch[use]]
        detectors = p.meter[use]%162
        d = np.linalg.norm(x[sources]-x[detectors,None],axis=-1).min(axis=1)
        fit = check['trained'][str(h)]
        def predict(name, dist):
            a,b,w,v = fit[name]
            return a*expit((p.lag[use]-b-v*dist)/w)
        a,b = predict('half',d),predict('chord',p.chord[use])
        y = tape['rate'].reshape(-1,4)[p.meter[use]]
        obs = (y*p.axis[use]).sum(1)
        delta = ((obs-a)**2-(obs-b)**2).sum()
        coeff = np.zeros((info['passes']*162,4))
        np.add.at(coeff,p.meter[use],(a-b)[:,None]*p.axis[use])
        actual = check['results'][str(h)]['local']['histories'][key]['scores']['half']
        assert delta == pytest.approx(actual['extra'], abs=1.e-6)
        assert np.sqrt(12)*np.linalg.norm(coeff) == pytest.approx(actual['se'])


def test_measured_forcing_and_flat_view():
    from . import flat_inbox
    data = saved('flat_inbox')
    assert len(data['resolved']) == 3 and not data['cancel']
    manifest = json.loads((HERE/'clock_replica'/'manifest.json').read_bytes())
    residuals = []
    for key,row in manifest.items():
        log,tape,_ = view.clock_trial.read(HERE/'clock_replica',key,row)
        d = flat_inbox.reports(log,tape)
        impulse = d['j']-d['loop']
        # Differenced rather than accumulated coordinates for the same comparison.
        p = d['close'].copy()
        p[:-1] = (p[:-1]+d['opening'][1:])/2
        v = np.full(len(p),1.5)
        v[-1] = 3.
        D = np.eye(len(p))-np.eye(len(p),k=-1)
        for j in range(8):
            var = d['alpha'][j]*d['k'][j]**2/3
            C = (D*v)@D.T+var*np.eye(len(p))
            r = D@p[:,j]-impulse[:,j]
            residuals.append(r@np.linalg.solve(C,r))
        # A dipole at radius one and first admissible window weights the two
        # symmetric pulses by -1/2 and +1/2 exactly.
        dipole = data['tests'][key]['unit_radius']['bands'][0]
        np.testing.assert_allclose(dipole['first_impulse'], .5*(impulse[1,:3]-impulse[0,:3]))
        np.testing.assert_allclose(dipole['first_electric'], .5*d['close'][1,:3]-d['close'][0,:3])
    assert sum(residuals) == pytest.approx(data['transfer']['memory']['chi2'])
