"""Independent checks on the Spindle transfer experiment and paired Loom controls."""
from itertools import product
import json
from math import erfc

import numpy as np
import pytest
from scipy.stats import chi2

from ..chime import ports, sphere
from ..unison_loom import balance, connection
from . import clock, clock_trial as trial, launch_radius, two_turns as turns


def direct_first(info, tape, m):
    """Transport all five unit vectors in earlier legal batches from the tuples."""
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    eig, vec = np.linalg.eigh(ports.H[m.port])
    gates = (vec*np.exp(1j*z[:,None]*eig)[:,None,:])@connection.adj(vec)
    words = sphere._codes(info).reshape(m.n, -1, 3)[:,0].astype(int)
    transformation = np.tile(np.eye(5, dtype=complex), (m.n, 1, 1))
    current = np.arange(m.n)
    for ids in sorted(range(len(m.pair)), key=lambda e:
                      sorted((info['ballots'][h] for h in m.pair[e]), reverse=True), reverse=True):
        i, j = m.pair[ids]
        u = gates[ids]
        a = u@transformation[i]
        b = u.conj().T@transformation[j]
        code = words[j, m.slot[ids, 1]]
        if code//27 != code//3%3 and (code//27+code//9%3)%2:
            transformation[i], transformation[j] = u.conj().T@b, u@a
            current[i], current[j] = current[j], current[i]
        else:
            transformation[i], transformation[j] = a, b
    idx = np.flatnonzero((words//3%3 != words//27).any(1))
    row = (transformation[idx,0]+np.where(idx%2,-1j,1)[:,None]*transformation[idx,3])/np.sqrt(2)
    return gates, current, idx, row


def check_electric(info, tape, m, gates, limits):
    # Check the integer certificate against independent unrounded initial traces,
    # and use opposite endpoint reports and a different projector for the errors.
    mesh = connection.Mesh(info)
    loop = connection.channels(mesh.loops(gates))
    z = (2*loop[:,1]-3*loop[:,3])/5
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    B = C*(6/abs(C).sum(0))
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    f = words[m.pair[:,1], :, m.slot[:,1]].T
    j = (f//27-f//3%3)[:-1]
    o = (tape['lo'][1:]+tape['hi'][1:])/2
    c = tape['close'][:-1]
    h = trial.force(m, tape['lo'][0], tape['hi'][0])
    np.testing.assert_allclose(h, z, atol=1.e-13, rtol=0.)
    v, w = trial.budget.weights(B,h,j.cumsum(0)-c,2)
    assert np.all((v@C)*z >= np.max(abs(w@C),axis=0)-1.e-11)
    assert not (D@v).any() and not (w@D.T).any()
    q = np.linalg.qr(D[1:].T)[0]
    residual = o-c
    energy = (np.sum(residual**2)-np.sum((residual@q)**2))/6
    sd = np.sqrt(energy/chi2.ppf(.0005, len(o)*(len(v)-len(q.T))))+1.e-8
    first = v@(j[0]-o[0])+4*sd*np.sqrt(3)*np.linalg.norm(v)+1.e-7
    variance = 6*(np.sum(w*w)-np.sum(w[:-1]*w[1:]))
    later = np.sum(w*(j[1:]-np.diff(o,axis=0)))-4*sd*np.sqrt(variance)-1.e-7
    g = np.log1p(2.4*first/later)+1.e-8
    assert min(first,later)>0
    assert g == pytest.approx(limits['estimated'],abs=1.e-9)
    return g


def independent_scores(current, idx, row, charge, g, plus, spindle):
    """Direct spectral comparison and an independent 2049-point phase scan."""
    n = len(current)
    site, lengths = idx.copy(), np.zeros(len(idx), int)
    for i in range(1,n+1):
        site = current[site]
        lengths[(lengths==0)&(site==idx)] = i
    assert min(lengths)>0
    G = np.diag([0.,0.,0.,1.,1.])
    if spindle:
        G = ports.H[1]+ports.H[ports.OPPOSITE[1]]+(1+clock.RHO)*G
    eig, P = np.linalg.eigh(G)
    coeff = (row@P)*(P.conj().T@trial.reader.RESET)
    def forecast(x):
        return abs(np.sum(coeff[:,None,:]*np.exp(-1j*x[...,None]*eig),axis=2))**2
    p = forecast(np.full((len(idx),1),clock.LOW))[:,0]
    cap = lengths[:,None]*g*np.log(3)/(2*np.pi)
    scan = forecast(cap*np.linspace(0,1,2049))
    def score(q):
        ratio = np.log(np.where(plus,p,1-p))-np.log(np.where(plus,q,1-q))
        return np.array([ratio.sum(),ratio[charge].sum()])
    q = np.clip(p, scan.min(1), scan.max(1))
    # Invert the ray-distance bound using the two possible sign amplitudes.
    r = scan[:,0]
    u = np.minimum((eig.max()-eig.min())*cap.ravel()/2,np.pi/2)
    a, b = np.sqrt(r), np.sqrt(1-r)
    low = np.maximum(0,a*np.cos(u)-b*np.sin(u))**2
    high = 1-np.maximum(0,b*np.cos(u)-a*np.sin(u))**2
    return p, score(q), score(np.clip(p,low,high))


@pytest.mark.parametrize('panel', ['known','fresh'])
def test_replay(panel):
    reference = json.loads((clock.HERE/f'clock_trial_{panel}.json').read_bytes())
    for name in ('spindle','loom'):
        base = trial.ROOTS[name]
        if panel == 'fresh':
            base = base/'clock_replica'
        assert trial.booking.digest(base/'manifest.json') == reference[name]['manifest']
        manifest = json.loads((base/'manifest.json').read_bytes())
        rows = []
        for key, target in reference[name]['runs'].items():
            info, tape, signs = trial.read(base, key, manifest[key])
            plan = trial.design(info, tape, signs != 0, name=='spindle')
            result = trial.evaluate(plan, signs)
            rows.append(result)
            assert result['counts']==target['counts']
            m = trial.reader.layout(info)
            gates, current, dest, vectors = direct_first(info,tape,m)
            origin, age = launch_radius.starts(info,clock.STOP)
            np.testing.assert_array_equal(origin,plan['origins'])
            np.testing.assert_array_equal(age,plan['age'])
            np.testing.assert_array_equal(current[dest],origin[:len(dest)])
            g = check_electric(info,tape,m,gates,result['limits'])
            charge = plan['tags'][plan['first'],1]!=0
            p, score, spread = independent_scores(current,dest,vectors,charge,g,signs[0,dest]>0,name=='spindle')
            np.testing.assert_allclose(p,plan['p'][plan['first']],atol=1.e-12,rtol=0.)
            for i, tag in enumerate(('all','retained')):
                values = result['optical'][tag]
                assert abs(score[i]-values['offset_estimated'])<.002
                assert abs(spread[i]-values['offset_spread'])<.0001
                for col, value in values.items():
                    assert value==pytest.approx(target['optical'][tag][col],abs=1.e-5)
        pooled = trial.pooled(rows)
        for test, r in pooled['arrival'].items():
            assert abs(r['score']-reference[name]['pooled']['arrival'][test]['score']) < .1
        assert pooled['arrival']['total_split']['score'] > trial.LIMIT
        assert pooled['optical']['all']['offset_estimated'] > trial.LIMIT
        assert (pooled['optical']['retained']['offset_estimated'] > trial.LIMIT)==(name=='spindle')
        assert pooled['optical']['retained']['offset_spread'] < trial.LIMIT


def test_composite_mixtures_and_extra_turns():
    # A noncommuting family with degree up to three. Check the continuous
    # certificate independently at off-grid angles and integrate all outcomes.
    d = np.zeros(4,clock.DTYPE)
    d['age'] = [1,2,3,1]
    d['high'] = [.22,.28j,.4,.12j]
    d['poly'][:,:4] = [[.2j,.32,0,0],[.12j,.2,.35j,0],[.16,.19j,.12,.1],[.24,.5j,0,0]]
    p = turns.nominal(d, True)
    q, cost = turns.mixed(d,p)
    w = (p-q)/(q*(1-q))
    family = turns.TotalTurns(d)
    _, bound = family.support(w,q,4096)
    outcomes = np.array(list(product([False,True], repeat=len(p))))
    factors = np.exp(turns.log_ratio(p,q,outcomes).sum(1)-cost)
    for x in np.linspace(.03,16*np.pi,80):
        y = np.linspace(.01,2*np.pi,25)[:,None]
        t = np.sum(d['poly']*np.exp(-1j*x*np.arange(clock.STOP+1)/d['age'][:,None]),axis=1)
        r = abs(t+d['high']*np.exp(-1j*y))**2
        assert np.max((r-q)@w) <= bound+1.e-10
        r = .7*r+.3*r[::-1]
        pmf = np.where(outcomes,r[:,None,:],1-r[:,None,:]).prod(2)
        assert np.max(pmf@factors)<=1+1.e-10
    assert 60/1600+32*erfc(4/np.sqrt(2))/2+16*.0005<.05


def direct_hands(info, tape, mask):
    """Propagate both clock prescriptions directly without fitting a flight chart."""
    mesh = connection.Mesh(info)
    m = trial.reader.layout(info)
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    force = balance.observations(info, tape, mask.astype(int))[2]
    hands = np.tile(trial.reader.RESET, (2,m.n,1))
    gen = np.diag([0.,0.,0.,1.,1.])
    spindle = ports.H[1]+ports.H[ports.OPPOSITE[1]]+(1+clock.RHO)*gen
    eig, v = np.linalg.eigh(np.array([spindle,gen]))
    free = (v*np.exp(-1j*clock.LOW*eig)[:,None,:])@connection.adj(v)
    field = np.zeros((len(m.pair),5,5),complex)
    result = []
    for t, ask in enumerate(mask[:clock.STOP]):
        z = (tape['lo'][t]-tape['hi'][t])/np.sqrt(12)
        phase = np.expm1(1j*z[:,None,None])
        turn = np.eye(5)+phase*ports.P[m.port]+phase.conj()*ports.Q[m.port]
        if t == 0:
            link = turn
        hands = hands@free.transpose(0,2,1)
        for edges in m.visits:
            i,j = m.pair[edges].T
            code = words[j,t,m.slot[edges,1]]
            moved = ((code//27+code//9%3)%2==1)&(code//3%3!=code//27)
            left = turn[edges]@hands[:,i,:,None]
            right = connection.adj(turn[edges])@hands[:,j,:,None]
            hands[:,i] = np.where(moved[:,None,None],connection.adj(link[edges])@right,left)[...,0]
            hands[:,j] = np.where(moved[:,None,None],link[edges]@left,right)[...,0]
        ids = np.flatnonzero(ask)
        value = hands[:,ids,0]+np.where(ids%2,-1j,1)*hands[:,ids,3]
        result.append(abs(value)**2/2)
        hands[:,ids] = trial.reader.RESET
        link,field = mesh.step(link,field,force[t])
    return np.concatenate(result,axis=1)


def test_blind_signs_and_direct_transport():
    """Alternate propagation and deliberately wrong clock, with only a firing mask."""
    root = clock.HERE/'clock_replica'
    for key, record in json.loads((root/'manifest.json').read_bytes()).items():
        info, tape, signs = trial.read(root, key, record)
        mask = signs != 0
        cal = (tape['lo']-tape['hi'])[:clock.STOP]
        rows = clock.design(info,cal,mask[:clock.STOP].astype(int))
        direct = direct_hands(info,tape,mask)
        np.testing.assert_allclose(turns.nominal(rows,True),direct[0],rtol=0.,atol=1.e-7)
        np.testing.assert_allclose(turns.nominal(rows,False),direct[1],rtol=0.,atol=1.e-7)
        assert np.max(abs(direct[0]-direct[1]))>.1
        with pytest.raises(TypeError):
            trial.design(info,tape,signs,True)
        first = rows[rows['write']==1]
        for spindle in (False,True):
            p = turns.nominal(first,spindle)
            for cap in (None,100.):
                limits = dict(estimated=cap,declared=cap)
                panel = turns.optical(first, limits, np.ones(len(p)), spindle)
                assert all(np.array_equal(q,p) for q in panel.values())


def test_grid_control():
    """An older flight grid need not fit new orderings. No clock test uses it."""
    from ..unison_loom import appointment_chart as chart
    root = clock.HERE/'clock_replica'
    cycles = {'L2-109093':[100,103,101,266,267,264], 'L2-112093':[54,55,52,40,43,41]}
    for key, rec in json.loads((root/'manifest.json').read_bytes()).items():
        info, _, _ = trial.read(root,key,rec)
        peers = info['partners']
        matrix, delta = chart.table(trial.reader.layout(info))
        offsets = chart.fit(matrix,chart.limits(delta,78,4))
        if key not in cycles:
            assert offsets is not None
            continue
        assert offsets is None
        path = cycles[key]
        terms = [(1+peers[j].index(i)-peers[i].index(j))*937//36-4
                 for i,j in zip(path,path[1:]+path[:1],strict=True)]
        assert sum(terms)==-1
