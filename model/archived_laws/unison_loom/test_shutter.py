"""Check local actuations against gates and matrix steps. Check the nested word test."""
import json

import numpy as np
import pytest
from scipy.special import logsumexp

from ..chime import sphere, ports
from ..unison.candidate import appointments
from . import actuation, nested, reader, connection, shutter
from .latency import packet
from .remote_trips import HERE, KEYS, Visits


def saved(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


def gates(info,tape):
    visits,pairs,index,*_ = appointments(info)
    layers = sphere._layers(pairs,visits,False)
    assay = reader.layout(info)
    signs = (tape['lo']>tape['hi']).astype(np.uint8)
    def changed(loads,t,e):
        bit = signs[t].copy()
        bit[e] ^= 1
        c = sphere._pass(loads,layers,bit[index]).astype(int)
        left = c[assay.pair[:,0],assay.slot[:,0]]
        return left//3%3-left//27
    return changed


@pytest.mark.parametrize('key',KEYS)
def test_local_changes(key):
    panel = saved('shutter')[key]
    assert shutter.panel(key)==panel
    book = Visits(key)
    info,tape,_,j,_,_,_,B = packet(key)
    changed = gates(info,tape)
    controls = actuation.targets(panel)
    mesh = connection.Mesh(info)
    tags = reader.layout(info)
    u = reader.pulses(ports.H[tags.port],(tape['lo'][0]-tape['hi'][0])/np.sqrt(12))
    p = np.zeros_like(u)
    for w in range(1,max(c['write'] for c in controls)+1):
        g = mesh.force(u)
        un,pn = mesh.step(u,p,j[w-1],g)
        full = connection.channels(mesh.loops(un))
        for control in controls:
            if control['write']!=w:
                continue
            local = np.array(book.ends[w-2],np.uint8)
            i,e = control['corner'],control['edge']
            alt = changed(local,w-1,e)
            assert 0 in local and 2 in local
            assert int((alt-j[w-1])@np.sign(B[:,i]))==control['delta']
            ids = alt!=j[w-1]
            actual = un.copy()
            actual[ids] = u[ids]@connection.drift(p[ids]+alt[ids,None,None]*connection.Y-connection.H*g[ids])
            y = connection.channels(mesh.loops(actual))[i]
            np.testing.assert_allclose(y,actuation.rotate(full[i],control['delta']),atol=1.e-11)
        u,p = un,pn


def direct_score(order,words,raw,field,truth):
    # Enumerate the remaining assignments directly and use cumulative posterior odds.
    alive = list(range(16))
    total = 0.
    seen = set()
    for i,k in enumerate(order):
        corners = [g for g,x in enumerate(field) if all(int(x)>>a&1 for a in order[i:])]
        assert seen.issubset(corners)
        seen = set(corners)
        residual = (words[:, :, corners]-raw[:,corners])
        scores = -np.sum(residual**2,axis=(1,2,3))/6
        new = [x for x in alive if (truth^x)&(1<<k)==0]
        total += logsumexp(scores[new])-logsumexp(scores[alive])+np.log(2)
        alive = new
    return total


@pytest.mark.parametrize('key',KEYS)
def test_long_and_short(key):
    data = saved('shutter')[key]
    words,raw = nested.forecast(key,data,True,end=80)
    for name in ['longer','nested']:
        old = saved(name)['runs'][key]
        n = old.get('last',60)-max(t['late'] for t in data['rows'])-1
        for label,m in nested.masks(data,raw.shape[1]):
            steps = old[label]['steps']
            path = tuple(r['bit'] for r in steps)
            trial = nested.score(words[:,:n],raw[:n],m,data['truth'],fixed=path)
            assert trial['log_e']==pytest.approx(old[label]['log_e'],abs=.002)
            assert trial['average']==pytest.approx(old[label]['average'],abs=.002)
            if label=='k1':
                val = direct_score(path,words[:,:n],raw[:n],m,data['truth'])
                assert val==pytest.approx(trial['log_e'],abs=1.e-8)
                assert sum(x['gain'] for x in steps)==pytest.approx(val,abs=.002)


def test_nested_null():
    # Under a common fixed panel the conditional factors telescope for every order.
    rng = np.random.default_rng(123)
    x = rng.normal(size=(16,2,5,4))
    y = rng.normal(size=(2,5,4))
    m = np.array([15,7,4,3,5])
    trials = [nested.score(x,y,m,i) for i in range(16)]
    for label in ['average','log_e']:
        assert np.mean(np.exp([p[label] for p in trials]))==pytest.approx(1.)
    assert len({tuple(e['bit'] for e in t['steps']) for t in trials})==1


def test_response_scores():
    actual = actuation.run()
    recorded = saved('actuation')
    assert actual['timing']==pytest.approx(recorded['timing'],abs=.0001)
    for k,row in actual['local'].items():
        assert row==pytest.approx(recorded['local'][k],abs=.0001)
    for key,x in actual['examples'].items():
        other = recorded['examples'][key]
        # The validated prefix can vary by platform. Compare only the fixed labels.
        assert x['windows'][1]==pytest.approx(other['windows'][1],abs=.0001)
        assert x['precision']<=1.e-5
        assert json.loads(json.dumps(x['chains']))==other['chains']
