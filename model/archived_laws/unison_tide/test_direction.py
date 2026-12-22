"""Independent calibration of the signed determinant from raw meter columns."""
import json

import numpy as np

from . import direction as read


def test_noise_and_common_gain():
    # Independent standardized columns for TWO seam ends, both pins, closing
    # edges, rate errors and drift recoil. Solve for positions by pseudoinverse.
    s = h = 1/3
    G = np.array([[1.,-1.,0.],[1.,0.,-1.],[0.,1.,-1.]])
    m = .4
    B = np.vstack((G, m*np.eye(3)))
    P = np.linalg.pinv(B)
    N = read.redundant(G, m*m)
    np.testing.assert_allclose(B.T@N, 0., atol=1.e-14)
    cov = 2*(P@P.T)/s+s/2*np.eye(3)
    d = np.array([.2,.4,.85])
    pred = np.array([5.,-4.,6.])
    p = np.array([-1.,3.,2.])
    for key, exponent in read.POWERS.items():
        a = d**exponent
        b = d**1.5 if key=='optical' else d
        W,L,c,stake = read.directions(cov, np.linalg.inv(cov), pred, a, b)
        assert 0 < stake < 1
        for gain in (-2.,0.,4.):
            def pivot(x):
                lo,hi,pin,dr,rate,cl,end = x.reshape(7,3)
                origin = np.array([1.,-2.,4.])
                opened = B@origin+np.r_[(lo+hi)/np.sqrt(2),pin]/np.sqrt(s)
                moved = origin+h*gain*a*p+dr*np.sqrt(s/2)
                closed = B@moved+np.r_[cl,end]/np.sqrt(s)
                V = W.T@(a*(p+rate/np.sqrt(2*s)))
                U = W.T@(P@(closed-opened))+L@(np.sqrt(s)*N.T@opened)
                return np.r_[V,U]
            center = pivot(np.zeros(21))
            np.testing.assert_allclose(center[2:], h*gain*center[:2], atol=1.e-13)
            columns = np.array([pivot(x)-center for x in np.eye(21)])
            np.testing.assert_allclose(columns.T@columns, np.diag([1,1,c,c]), atol=1.e-12)
            # Mean orientation under the rival with correctly predicted motion.
            assert np.linalg.det(W.T@np.column_stack((a*pred,h*b*pred)))>0


def test_orientation_and_power():
    d = np.array([[.2,.7,.85]])
    p = np.array([[20.,30.,-40.]])
    cov = np.eye(3)
    for sign in (-1,1):
        # Move off exact collinearity for the optical sanity check.
        delta = sign*d*p/3+np.array([[.001,0.,0.]])
        result = read.compare(p,delta,np.zeros((1,2)),cov,p,d)
        for k in ('constant','hand2','hand3'):
            assert result[k]['positive']==int(sign>0)
            assert result[k]['log_e']*sign>0
    # No predicted directional leverage when uniform, still keep the write.
    uniform = read.compare(p,d*p/3,np.zeros((1,2)),cov,p,np.full_like(d,.5))
    assert max(t['stake_squared'] for t in uniform.values())<1.e-24


def test_archive():
    archive = json.loads((read.HERE/'direction.json').read_bytes())
    reference = json.loads((read.HERE/'metric.json').read_bytes())
    for key, panel in archive.items():
        rows = panel['trials']
        for row, check in zip(rows,reference[key]['trials'],strict=True):
            assert all(row[k]==check[k] for k in ('key','sha256','writes'))
        assert panel['all']==read.score(rows)
        assert panel['shorter']==read.score([r for r in rows if r['key']!=panel['longest']])
    first = archive['L1']['trials'][0]
    trial = read.trial(read.HERE/'records'/first['key'])
    for k, d in first['tests'].items():
        for field, value in d.items():
            np.testing.assert_allclose(trial['tests'][k][field], value, atol=1.e-10)
