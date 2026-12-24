"""The linear predictions must survive withholding all target data."""
import json

import numpy as np
import pytest

from ..unison_dwell.read import receive
from . import surface, surface_forecast as forecast, quantum_surface as quantum
from .balance import design, observations
from .law import HERE
from .reader import H, S, replay


@pytest.mark.parametrize("key",["L1-8092","L2-7093"])
def test_spatial_frame_and_report_orientation(key):
    info,tape,signs,_ = receive(HERE/'records'/key)
    d = surface.read(key)
    P,V = d['P'],d['V']
    np.testing.assert_allclose(design(info)[0]@P,0,atol=1e-13)
    np.testing.assert_allclose(P.T@P,np.eye(8),atol=1e-13)
    np.testing.assert_allclose(V.T@(d['M'][:,None]*V),np.eye(8),atol=1e-13)
    assert np.min(np.concatenate(d['alignment']))>.999
    _,_,j,_,_,_,_,_,z,B = observations(info,tape,signs)
    expected = (j-z@B.T)@P
    np.testing.assert_allclose(surface.prediction(d,d['k']),np.cumsum(expected,axis=0),atol=1e-12)
    # Deliberately exclude closing reports and destroy opening averages.
    diff = (tape['lo']-tape['hi'])/2
    stripped = dict(lo=diff,hi=-diff,rate=tape['rate'])
    for k,v in surface.forcing(info,stripped,d).items():
        np.testing.assert_allclose(v,d[k],atol=1e-12)


def test_low_mode_electric_means_from_independent_sources():
    key = 'L2-9093'
    d = surface.read(key)
    info,tape,signs,_ = receive(HERE/'records'/key)
    z = tape['lo']-tape['hi']
    allowed = {k:d[k] for k in ('k','V','sgn','x0','j')}
    external = forecast.drive(info,z,allowed)
    projected = forecast.oscillator(allowed,external)
    reference = replay(info,dict(lo=z/2,hi=-z/2),signs!=0,stop=len(external))
    np.testing.assert_allclose(projected[2::3],reference['electric']@d['P'],atol=2e-10)
    np.testing.assert_allclose(projected[3::3],projected[2:-1:3],atol=1e-12)
    np.testing.assert_allclose(forecast.oscillator(d,0*external)[2::3],
                               surface.weak(d['x0'],d['j'],d['k'])[:len(external)],atol=1e-12)


def test_active_controls_and_counts():
    result = surface.run()
    saved = json.loads((HERE/'surface.json').read_bytes())
    for group in ['L1','L2','shorter']:
        for k,v in result[group]['joint'].items():
            assert v==pytest.approx(saved[group]['joint'][k],abs=1e-7)
    assert result['L2']['joint']['native']['n']==2896
    assert result['L2']['joint']['weak_round']['tail']<1.e-30
    assert result['L2']['quadrupole']['flat_bands']['loop_score']>5


@pytest.mark.parametrize('k',[.5175,.885,1.6707])
def test_initial_covariance_and_quantum_kicks(k):
    t,alpha = 11,.54
    quiet = quantum.quiet(k)
    step = np.array([[1-(H*k)**2,H],[-H*k*k,1.]])
    np.testing.assert_allclose(step@quiet@step.T,quiet,atol=1e-13)
    assert np.linalg.det(quiet)==pytest.approx(9.)
    u,v = quantum.response(t,k,alpha)
    assert np.array_equal(np.triu(v),np.zeros_like(v))
    U,V = quantum.impulse(t,k,alpha)
    # Undo whitening, then build residuals directly in interleaved probe order.
    eye = np.eye(3*t)
    select = np.vstack([eye[::3],eye[2::3]])+H*k*U@eye[1::3]
    R = select*np.tile(np.sqrt([1/S,alpha/S,1/S]),t)
    np.testing.assert_allclose(R@R.T,V,atol=1e-12)
    np.testing.assert_allclose((R@u)@(R@u).T,quiet[1,1],atol=1e-12)
    np.testing.assert_allclose((R@v)@(R@v).T,9*k*k*S/alpha*U@U.T,atol=1e-12)


def test_joint_noise_budget_for_all_archives():
    result = quantum.run()
    assert result['measurements']==10080
    assert result['panels']['all']['upper95']==pytest.approx(.01422350,abs=1e-7)
    assert result['limits']['independent']['bound']<.05
    assert result['limits']['correlated']['bound']<.5
    data = json.loads((HERE/'surface.json').read_bytes())
    kl = 0.
    for key,pair in result['scores'].items():
        d = data[key[:2]]
        t = json.loads((HERE/'manifest.json').read_bytes())[key]['writes']
        for i,row in zip((0,3),pair,strict=True):
            u,v = quantum.response(t,d['k'][i],d['alpha'][i])
            x = result['limits']['independent']['kappa']
            ev = np.linalg.eigvalsh(x*(u@u.T)+x*x*(v@v.T))
            kl += row['dof']*np.sum(ev-np.log1p(ev))/2
            x = result['limits']['correlated']['kappa']
            extra = np.eye(3*t)*.5-x*(u@u.T)-2*x*x*(v@v.T)
            assert np.linalg.eigvalsh(extra).min()>.14
    assert np.sqrt(kl/2)<result['limits']['independent']['bound']


def test_conditional_forecast():
    out = forecast.run()
    saved = json.loads((HERE/'surface_forecast.json').read_bytes())
    for label in ('L1','L2','shorter','all'):
        for key in ('small','unit','zero','no_m'):
            assert out[label][key]==pytest.approx(saved[label][key],abs=1e-6)
    assert out['all']['n']==3672
    assert abs(out['all']['small']['gain'])<.01
    assert out['all']['unit']['gain']<-1000
    assert out['all']['no_m']['gain']<-1000
