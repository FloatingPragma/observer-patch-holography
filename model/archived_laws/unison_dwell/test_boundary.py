from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.hermite import hermgauss

from ..unison.round_screen import geometry, law, receive
from . import boundary, counter, read, repeat


HERE = Path(boundary.__file__).parent


def test_paired_position_inversion_and_hands():
    log,tape,signs,_ = read.receive(HERE/'repeat'/'L1-3402')
    c = geometry.chart(log['faces'])
    G,m2 = read.matrices(c)
    basic,C,x0,x1 = boundary.observations(c,G,m2,tape)
    B = np.vstack([G,np.sqrt(m2)*np.eye(len(c.area))])
    raw = np.hstack([tape['close'],tape['rate'][:,:,2]])
    np.testing.assert_allclose(np.linalg.lstsq(B,raw.T,rcond=None)[0].T,x1,atol=1.e-11)
    np.testing.assert_allclose(C@basic,np.eye(len(c.area))/law.S,atol=1.e-12)
    d = counter.replay(c,tape['rate'][:,:,1])
    faces = np.asarray(log['faces'])
    mean = d@c.area/c.area.sum()
    def logp(w):
        phases = np.zeros(len(faces))
        result = 0.
        for row,s in zip(w,signs):
            phases += row[faces].mean(axis=1)*np.pi/6
            ask = s!=0
            e = np.where(np.arange(len(s))%2==0,np.cos(phases),-np.sin(phases))
            result += np.log((1+s[ask]*e[ask])/2).sum()
            phases[ask] = 0.
        return result
    base = logp(d)
    ratios = boundary.hands(signs,d,faces,mean)
    for i in [40,44,80,92]:
        alt = mean[:,None]+boundary.GRID[i]*(d-mean[:,None])
        assert abs(base-logp(alt)-ratios[i])<1e-10


def test_noise_normalization_when_exposure_changes():
    # Current rate error selects the variance of the next opening read.
    # Integrate numerically over both errors, then check the mixture formula.
    z,w = hermgauss(60)
    w = w/np.sqrt(np.pi)
    e = z*np.sqrt(2.)
    k = np.where(abs(e+1.3)>2,1.,0.5)
    L = e[:,None]+k[:,None]*e[None,:]
    V = 1+k[:,None]**2
    for b in [-1.4, .2, 1.]:
        exp = np.exp(b*L-b*b*V/2)
        assert abs(w@exp@w-1)<1.e-12
    # Direct integration over the Gaussian mixture.
    t = e/np.sqrt(boundary.RHO)
    value = np.log(w@np.exp(4*t-t*t*15/2))
    assert abs(boundary.log_mixture([4,0,15,0,0],0)-value)<1e-12


def test_component_operators_and_residuals():
    log,tape,_,_ = read.receive(HERE/'repeat'/'L1-2402')
    c = geometry.chart(log['faces'])
    G,m2 = read.matrices(c)
    rate = tape["rate"][:,:,1]
    d = counter.replay(c,rate)
    y = np.sqrt(c.area)
    for row in d:
        neighbour,K,local,bend,mass = boundary.directions(c,G,m2,row)
        np.testing.assert_allclose(K@y, m2*row*y+G.T@(G@(row*y))/4,atol=1e-12)
        np.testing.assert_allclose(neighbour,neighbour.T,atol=1.e-12)
        assert not np.any(np.diag(neighbour))
        np.testing.assert_allclose(K-local,np.average(row,weights=c.area)*(G.T@G+m2*np.eye(len(y))))
    # Deterministic identity on two consecutive writes. No filtering required.
    K0 = G.T@G+m2*np.eye(len(y))
    u = d[:2]
    x = np.stack([np.sin(y),np.cos(y)])
    p = np.stack([np.cos(y),np.sin(y)])
    closed = x+law.H*u*p
    x[1] = closed[0]
    closed[1] = x[1]+law.H*u[1]*p[1]
    M = law.H/2*sum(boundary.directions(c,G,m2,v)[1] for v in u)
    force = np.stack([p[0],p[1]-p[0]+M@x[1]])
    actual = boundary.compare(c,G,m2,p,force,u,x,closed,K0,np.linalg.inv(K0)/law.S)
    for result in actual.values():
        assert abs(result[0])<1.e-11


def test_primary_archive_and_grid():
    saved = json.loads((HERE/'boundary.json').read_text())['new']
    report = boundary.summarize(saved['trials'])
    assert len(saved['trials']) == len(repeat.BOOKINGS) == 8
    assert report['pairs']==160 and report['writes']==322
    assert report['checks']==44148 and report['signs']==11180
    assert report['contrasts']==saved['summary']['contrasts']
    manifest = json.loads((HERE/'repeat.json').read_text())
    for trial in saved['trials']:
        m = manifest[trial['key']]
        assert m['receipts']==trial['receipts']
        for filename,h in m['files'].items():
            assert sha256((HERE/'repeat'/trial['key']/filename).read_bytes()).hexdigest()==h
    for name in ['drift_local','kick_local','hand_local','neighbour']:
        assert report['contrasts'][name]['at_zero'] > np.log(160)
    assert report['contrasts']['curvature']['at_zero'] < np.log(20)
    example = saved['trials'][0]
    live = boundary.trial(HERE/'repeat'/example['key'])
    for key,row in live['scores'].items():
        np.testing.assert_allclose(row,example['scores'][key],rtol=1.e-8,atol=1.e-8)
