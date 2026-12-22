"""Independent checks on order, projected gains and learned predictors."""
import numpy as np
import pytest

from . import edges, field, forecast, diamonds
from .law import HERE
from ..unison.round_screen import geometry, law as arc
from ..unison_dwell import read
from ..unison_tide.order import distances


@pytest.fixture(scope='module')
def sample():
    return read.receive(HERE/'records/L1-7302')[:3]


@pytest.mark.parametrize('first',[True,False])
def test_dense_covariance(sample,first):
    z,K=field.panel(*sample)
    z=z[:4]
    s,h=arc.S,arc.H
    eye=np.eye(len(K))
    diag=eye/s + (s/2+h*h/s)*K
    special=eye*(1.5+1/(2*s)) + (s/4+h*h/(4*s))*K
    off=-eye/(2*s)
    count=len(z)-(not first)
    cov=np.block([[special if first and i==j==0 else diag if i==j else
                   off if abs(i-j)==1 else 0*eye for j in range(count)] for i in range(count)])
    matrix=z[-count:].reshape(-1,3)
    np.testing.assert_allclose(field.gram(z,K,first),matrix.T@np.linalg.solve(cov,matrix),atol=2e-10)


def test_held_coefficients():
    result=edges.run()
    assert result['edges']==480 and result['writes']==934
    assert result['audit']['wrong_orientation']==0
    for row in result['held'].values():
        r=row['risk']
        assert r['fitted']<r['uniform']<r['zero']<r['reversed']


def test_no_metric_or_modes(monkeypatch):
    def denied(*args,**kwargs):
        raise AssertionError('used supplied metric')
    monkeypatch.setattr(geometry,'chart',denied)
    monkeypatch.setattr(read,'matrices',denied)
    monkeypatch.setattr(np.linalg,'eigh',denied)
    result=forecast.run()
    assert result['count']==28188
    for row in result['scored'].values():
        assert min(row['squared'],key=row['squared'].get)=='signed'


def test_forecast_before_rate(sample):
    info,tape,signs=sample
    e=edges.incidence(info['faces'])
    X=np.zeros((len(e),1+e.max()))
    X[np.arange(len(e))[:,None],e]=[1,-1]
    u,v,w=forecast.features(info,tape,signs,X,1.)
    edit={k:x.copy() for k,x in tape.items()}
    edit['rate'][-1,:,1]+=100
    edit['close'][:]=0
    other,a,b=forecast.features(info,edit,signs,X,1.)
    np.testing.assert_allclose(u[-1]-tape['rate'][-1,:,1],other[-1]-edit['rate'][-1,:,1],atol=1e-12)
    np.testing.assert_array_equal(a,v)
    np.testing.assert_array_equal(b,w)


def test_diamond_against_literal_intervals(sample):
    info,_,signs=sample
    links=info['neighbors']
    d=np.stack([distances(links,i) for i in range(len(links))])
    for g in (4,8):
        for closed in (True,False):
            cert=diamonds.cover(d,g,closed)
            def weights(start,span):
                out=np.zeros((2*g+1,len(d)),int)
                for origin in range(len(d)):
                    seen=np.arange(2*g+1)[:,None]-start
                    out+=(seen>=d[origin]) & (span-seen>=d[origin])
                    if not closed:
                        out[start,origin]-=1
                        out[start+span,origin]-=1
                return out
            a=weights(0,2*g)
            assert np.all(a<=sum(c*weights(k,g) for c,k in zip(cert['coefficients'],cert['offsets'])))
            if not closed:
                assert int(np.sum(a*(signs[:2*g+1]!=0))) == (diamonds.certify(info,signs)
                      ['covers'][g//4-1]['first_signs']['total'])
    # A denser spatial event set can defeat the certificate.
    vertices=np.array(list(np.ndindex(11,11,11)))
    grid=np.max(np.abs(vertices[:,None,:]-vertices[None,:,:]),axis=-1)
    with pytest.raises(ValueError):
        diamonds.cover(grid,4)
