"""Local packet, detector, interval and reply checks for the last Loom signs."""
import json

import numpy as np
import pytest

from ..chime import delivery, ports
from ..unison import observer, versions
from ..unison_weave.law import PLUS, TEST, colours, FACE
from . import seal_clock as sc, seal_profile as sp, seal_trip as st
from .test_moments import compare


def saved(name):
    return json.loads((sc.HERE/(name+'.json')).read_bytes())


@pytest.mark.parametrize('module',[sc,sp,st])
def test_results(module):
    compare(module.collect(),saved(module.__name__.split('.')[-1]))


def local(p,level,delay,theta):
    # One owner's three contacts and local resets suffice after preparation.
    # Reconstruct turns by spectral decomposition and advance on every period.
    corners = np.array(p['face'])
    c = colours(level)[corners]
    gens = ports.H[FACE[(c^np.roll(c,-1))-1]]
    rows = [p['neighbors'].index(peer) for peer in p['peers']]
    # The appointment order need not match the oriented face order.
    powers = np.where(p['home']<np.array(p['peers']),1,-1)
    z = (p['lo']-p['hi'])[:,rows]*powers/np.sqrt(12.)
    e,v = np.linalg.eigh(gens[rows])
    codes = p['codes'].reshape(-1,3)
    reset = np.flatnonzero((codes//27!=codes//3%3).any(axis=1))
    start = 1+int(reset[-1]) if len(reset) else 0
    word = PLUS.copy()
    for turns in z[start:]:
        word[3:] *= np.exp(-1j*theta)
        for x,s,U in zip(turns,e,v,strict=True):
            word = U@(np.exp(1j*x*s)*(U.conj().T@word))
    word[3:] *= np.exp(-1j*delay*theta)
    return len(z)-start,abs(np.vdot(TEST[p['home']%2],word))**2


@pytest.mark.parametrize('key',sc.KEYS)
def test_receiver(key):
    folder = sc.HERE/'records'/key
    log = json.loads((folder/'home.json').read_bytes())
    with np.load(folder/'versions.npz') as b, np.load(folder/'pass.npz') as p:
        book = dict(b)
        packets = list(observer.packets(log,dict(p),book))
    d = sc.read(key)
    theta = sc.L1
    pred = sc.cf.plus(d,(d['age']+d['delay'])*theta)
    digest = saved('seal_clock')['records'][key]
    assert digest['writes']==log['passes']
    for i,p in enumerate(packets):
        inbox,routes = delivery.receive(log,packets,i)
        assert len(inbox)==len(d)
        delay = routes[-1][1]+1
        assert d['delay'][i]==delay
        age,prob = local(p,log['level'],delay,theta)
        assert age==d['age'][i]
        assert abs(prob-pred[i])<1.e-10
    hops = sc.distances(log['neighbors'])
    active = sc.sha256(book['active_root'].tobytes()).hexdigest()
    book['hand'][book['seal'][0]-1,0] *= -1
    with pytest.raises(ValueError,match='does not match'):
        sc.seal_bits(log,book,active,hops)


def test_zeros_and_alias():
    for k in sc.KEYS:
        d = sc.read(k)
        p = sc.cf.plus(d,(d['age']+d['delay'])*sc.THETA)
        zero = sc.cf.plus(d,d['age']*sc.THETA)
        mask = d['delay']%12==0
        assert mask.sum()==(80 if k.startswith('L1') else 60)
        np.testing.assert_allclose(p[mask],zero[mask],atol=1.e-13)
        reset = (d['age']==0)&(d['home']%2==0)&~d['plus']
        assert d['home'][reset].tolist()=={'L2-7093':[204],'L2-8093':[42],
                    'L2-9093':[2]}.get(k,[])
        np.testing.assert_allclose(p[reset],.75)
        np.testing.assert_allclose(zero[reset],1.)


def test_envelope_and_wrap():
    d = sc.read('L2-8093')
    grid = 256
    angles = np.arange(grid)*sp.TAU/grid
    h = sp.TAU/32768
    alpha = np.array([.39,.52,.53,2.,6.])
    rng = np.random.default_rng(146)
    for delay in [22,23,24]:
        g = d[d['delay']==delay]
        bound = sp.surface(g,g['age'],alpha,h,grid,2)
        for left,right in [(-1,-1),(-1,1),(1,-1),(1,1),rng.uniform(-1,1,2)]:
            phase = ((alpha[:,None,None]+left*h/2)*g['age']+
                     angles[None,:,None]+right*sp.TAU/grid)
            assert (sc.likelihood(g,phase)<=bound).all()
    j = sp.joint([d],alpha/h,h,grid)
    for b in [0,1,8,21,254,255]:
        for offset in [-.5,.5]:
            phase = ((alpha[:,None,None]-h/2)*d['age']+angles[None,:,None]+
                     ((b+offset)*(d['delay']-23)+.5)*sp.TAU/grid)
            assert (sc.likelihood(d,phase).max(axis=1)<=j[:,b]).all()


def test_expansion_relaxation():
    groups = [sc.read(k) for k in sc.KEYS[5:]]
    x = saved('seal_trip')['expansion']
    assert min(x['first_gap'],*x['fine'][:4])>sp.LOG20>x['fine'][4]
    assert max(g['delay'].max() for g in groups)==24
    assert 87+23/4 < 155
    for b,bound in zip(x['limits'],x['fine'],strict=True):
        for alpha in [.521,.525,.528]:
            score = 0.
            for i,d in enumerate(groups):
                shift = (d['delay']-23)*alpha*np.where(d['delay']==22,b,b*(2-i)/2)
                phase = np.arange(512)[:,None]*sp.TAU/512+shift+alpha*d['age']
                score += sc.likelihood(d,phase).max()
            assert x['reference']-score>=min(bound,x['first_gap'])


def test_segments_directly():
    cases = saved('seal_trip')
    for name in ['early','late']:
        r = cases[name]
        info,tape,*_ = st.load_signal.packet(r['key'])
        mesh = sc.reader.layout(info)
        w = r['write']-1
        path = r['path']
        codes = sc.balance.sphere._codes(info).reshape(mesh.n,-1,3)
        starts = codes[:,w,0]//27
        for mask,result in enumerate(r['options']):
            z = starts.copy()
            for edges in mesh.visits:
                u,v = mesh.pair[edges].T
                win = tape['lo'][w,edges]>tape['hi'][w,edges]
                for j,e in enumerate(r['seams']):
                    if e in edges:
                        if j==len(r['seams'])-1 and name=='early':
                            assert (z[path[-1]],z[path[-2]])==(1,result)
                        if mask&(1<<j):
                            win[edges==e] ^= True
                total = z[u]+z[v]
                z[u] = total//2+win*(total%2)
                z[v] = total-z[u]
                if name=='late' and r['seams'][-1] in edges:
                    assert z[path[-1]]==result

def test_waiting_charts():
    from . import seal_wait
    from scipy.integrate import quad
    log = saved('seal_wait')
    compare(seal_wait.collect(),log)
    for obj in log['records'].values():
        k,end = obj['stages'],obj['seal']
        # Even the diameter at the very last epoch fits inside one slot.
        assert np.exp(-seal_wait.FAST*end)/(2*k)>2*log['radius']
        for row in obj['charts']:
            assert min(row['active'],row['delivery'])>0
            for t,dt in zip([0,obj['writes']],row['hypothetical_echo'],strict=True):
                distance = quad(lambda s: np.exp(-row['h']*s),t,t+dt)[0]
                assert distance==pytest.approx(2*log['radius'])


def test_replay():
    from . import seal_view
    doc = seal_view.render()
    assert 'LOOM_SEAL_DATA' not in doc
    payload = json.JSONDecoder().raw_decode(doc.split('const data=',1)[1])[0]
    for k,data in payload.items():
        assert data==saved('seal_'+k)['records']

def test_conditional_count_distribution():
    report = saved('seal_clock')
    limit = report['counts']['maximum']
    quiet = 1.
    for k,r in report['records'].items():
        p = np.array(r['rows'])[:,-1]
        grid = np.arange(len(p)+1)
        # Characteristic function on all roots of unity, invert for the count law.
        z = np.exp(-2j*np.pi*grid/len(grid))[:,None]
        pmf = np.fft.ifft(np.prod(1-p+z*p,axis=1)).real
        mu = pmf@grid
        sd = np.sqrt(pmf@(grid-mu)**2)
        stat = abs((grid-mu)/sd)
        observed = stat[r['plus']]
        tail = pmf[stat>=observed-1.e-8].sum()
        assert tail==pytest.approx(report['counts']['cases'][k]['tail'],abs=1.e-9)
        quiet *= pmf[stat<limit-1.e-8].sum()
    assert 1-quiet==pytest.approx(report['counts']['tail'],abs=1.e-9)
