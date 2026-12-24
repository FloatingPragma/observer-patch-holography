"""Cross-check the arithmetic certificate, angular controls and readings."""
import json
from itertools import permutations

import numpy as np
import pytest
from scipy.linalg import eigh

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from . import carrier, slow_band, surface
from .law import HERE
from .sweep import oriented


def test_pivots_and_radical():
    assert slow_band.inertia(np.array([[2,3],[3,2]]))=='+-'
    assert slow_band.positive(-2,1) and not slow_band.positive(-3,1)
    assert slow_band.positive(3,-1) and not slow_band.positive(2,-1)
    assert not slow_band.positive(0,0)
    with pytest.raises(ArithmeticError):
        slow_band.inertia(np.zeros((2,2),int))


def test_integer_certificate():
    assert slow_band.run()==json.loads((HERE/'slow_band.json').read_bytes())


@pytest.mark.parametrize('key',['L1-6092','L2-7093'])
def test_two_different_triples(key):
    info,_,_,_ = receive(HERE/'records'/key)
    C,_ = oriented(info)
    K = C.T@C
    V,P,roots,D = carrier.spatial(C)
    assert V.shape[1]==3
    assert np.ptp(eigh(K,np.diag(np.diag(K)/6),eigvals_only=True)[1:4])<1.e-12
    A = (D==1).astype(int)
    Y = V[roots]
    np.testing.assert_allclose(A@Y,np.sqrt(5)*Y,atol=1e-12)
    np.testing.assert_allclose(Y@Y.T/np.mean(np.sum(Y**2,axis=1)),slow_band.gram(D),atol=1e-12)
    np.testing.assert_allclose(slow_band.gram(D,True)@Y,0,atol=1e-12)
    np.testing.assert_allclose(P@P.T, surface.frame(info)['P'][:,:3]@surface.frame(info)['P'][:,:3].T,atol=1e-12)
    # A changed port numbering does not affect the representation check.
    A0 = ((ports.N@ports.N.T)>.1).astype(int)-np.eye(12)
    np.testing.assert_allclose(A0@ports.N,np.sqrt(5)*ports.N,atol=1e-12)
    np.testing.assert_allclose(A0@ports.M,-np.sqrt(5)*ports.M,atol=1e-12)
    for axes in (ports.N,ports.M):
        for tri in permutations((0,1,5)):
            assert abs(np.linalg.det(axes[list(tri)]))>.3
    # A single removed edge must not silently keep the same certificate.
    with pytest.raises(ValueError):
        slow_band.certificate(C[1:].T@C[1:])


def test_mirror_mutation(monkeypatch):
    info,_,_,_ = receive(HERE/'records'/'L2-7093')
    words = sphere._codes(info).copy()
    peer = info['partners'][0][-1]
    j = info['partners'][peer].index(0)
    v = int(words[peer,j])
    words[peer,j] = v-v%3+(v+1)%3
    monkeypatch.setattr(sphere,'_codes',lambda _:words)
    with pytest.raises(ValueError,match='placements'):
        carrier.panels(info)


def test_all_surveys_and_controls():
    book = carrier.run()
    saved = json.loads((HERE/'carrier.json').read_bytes())
    for key,r in book['runs'].items():
        comparison = r['survey']
        assert comparison['rank']==comparison['motion_rank']==r['difference_rank']==3
        assert comparison['minimum_squared_separation']>1e-4
        assert comparison['held_error']<1e-12 and comparison['mean_error']<1e-12
        assert r['raw_rank']>3 and r['pass_mean']['leak']>.08
        assert comparison['nonplanar_fraction']==pytest.approx(saved['runs'][key]['survey']['nonplanar_fraction'])
    assert book['L2']['detector']['slow']==pytest.approx(saved['L2']['detector']['slow'])
    assert book['L2']['detector']['slow_reflected'][0]>50
    assert book['L2']['common']['upper_tail']<1.e-50
    assert book['L2']['difference']['upper_tail']>.1
    assert book['L2']['common']['plane_bound']<1e-12
    assert book['shorter']['common']['plane_bound']<.003
    assert book['L2']['common']['separate_bound']>.2
    assert book['L2']['difference']['plane_bound']>.9


def test_temporal_projection_and_conservative_rank_bound():
    from . import plane
    data = plane.run()
    saved = json.loads((HERE/'plane.json').read_bytes())
    for group in ('L1','L2','shorter'):
        for k,r in data[group].items():
            for name,values in r.items():
                assert values == pytest.approx(saved[group][k][name],abs=1e-9)
    assert data['L2']['blocks_signal']['separate']['df']==39
    assert data['L2']['blocks_noise']['separate']['regression_bound']>.9
    assert data['L2']['forecast_signal']['separate']['regression_bound']>.3
    # The compression preserves any affine-plane constraint after centering.
    t = np.arange(13.)
    features = np.column_stack([np.sin(t),np.cos(t),np.cos(t)+np.sin(t)+1])
    X = np.eye(5)[np.arange(13)%5]
    a,n = plane.low_rank(features,X,True)
    np.testing.assert_allclose(a@np.array([1,1,-1]),0,atol=1e-12)
    assert n==4
    # For fixed noiseless normal e3, regression always bounds min singular value.
    z = np.column_stack([np.cos(t),np.sin(t),t**2])
    error = z[:,2]-z[:,:2]@np.linalg.lstsq(z[:,:2],z[:,2],rcond=None)[0]
    assert np.linalg.eigvalsh(z.T@z)[0] <= error@error
