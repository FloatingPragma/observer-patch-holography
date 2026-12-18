"""Independent checks of projections, conditional forecasts and geometry."""
import json

import numpy as np
import pytest

from . import facets, reader, relativity as kg
from .law import HERE


def stored(name):
    return json.loads((HERE/f'{name}.json').read_bytes())


@pytest.mark.parametrize('key',['L1-6092','L2-7093'])
def test_conditioning_and_predictions(key,monkeypatch):
    info,tape,signs,receipt = kg.receive(HERE/'records'/key)
    inst,d,y = kg.data(key)
    for name in ['rate','close']:
        tape[name].fill(np.nan)
    tape['lo'][1:] = np.nan
    tape['hi'][1:] = np.nan
    monkeypatch.setattr(kg,'receive',lambda path:(info,tape,None,receipt))
    _,other,missing = kg.data(key)
    assert np.isnan(missing[1:]).all()
    for name in d:
        np.testing.assert_allclose(other[name],d[name],atol=1.e-10)
    # Reconstruct the native detector mean by an independent path.
    diff = np.zeros_like(tape['lo'])
    diff[0] = tape['lo'][0]-tape['hi'][0]
    out = reader.replay(info,dict(lo=diff,hi=0*diff),signs,stop=kg.WINDOW)
    p = out['electric']@inst['P']
    g = (2*out['loop'][:,:,1]-3*out['loop'][:,:,3])/5
    rows = np.stack((np.roll(p,1,axis=0),(g*inst['sgn'])@inst['V'],p),axis=1)
    rows[0,0] = 0.
    np.testing.assert_allclose(kg.propagate(**d,k=inst['k']),rows.reshape(-1,24),
                               atol=1.e-10)
    np.testing.assert_allclose(inst['P'].T@inst['P'],np.eye(24),atol=2.e-13)
    assert min(inst['alignment'])>.99


def test_sampled_rotation_and_signs():
    x,k = np.array([.7,.2]),np.array([.51,.86])
    j,m = np.array([[.25,.45],[.5,.7]]),np.array([[.9,.7],[.4,.2]])
    out = kg.propagate(x,j,m,k)
    p = np.zeros_like(x)
    for i in range(2):
        g = k*x+m[i]
        end = p+j[i]-kg.H*k*g
        np.testing.assert_allclose(out[3*i:3*i+3],np.stack([p,g,end]),atol=1e-14)
        x,p = x+kg.H*end,end
    with pytest.raises(ValueError):
        kg.dispersion([.5,1.1])
    with pytest.raises(ValueError):
        kg.dispersion([1.,.5])


def test_scoring_and_controls():
    result = kg.run()
    saved = stored('relativity')
    low = result['groups']['all_low']['low']['kg']
    assert low['n']==3672
    assert low['chi2']==pytest.approx(stored('surface_forecast')['all']['small']['chi2'])
    for key,block in result['groups'].items():
        for name,group in block.items():
            for code,s in group.items():
                ref = saved['groups'][key][name][code]
                for field in ['n','chi2','gain_vs_classical_mesh','separation']:
                    assert s[field]==pytest.approx(ref[field],abs=1.e-7)
    third = result['groups']['L2']['third']
    assert third['kg']['two_sided']<.002
    assert third['kg']['upper']>.5
    assert third['quadratic']['gain_vs_classical_mesh'] < -100


def test_polyhedral_control():
    report = facets.run()
    for level,block in report.items():
        np.testing.assert_allclose(block['mu'],stored('facets')[level]['mu'],atol=1.e-7)
        s = block['groups']['L2']
        assert min(s['alignment'])>.999
        assert s['third']['two_sided']>.3
        assert s['fourth']['toward_mesh']>4
        assert block['groups']['L1']['third']['toward_mesh']>4
        for name in ['third','fourth']:
            ref = stored('facets')[level]['groups']['L2'][name]
            assert s[name]['toward_mesh']==pytest.approx(ref['toward_mesh'],abs=1.e-6)
