"""Rebuild current, electrical meter and independent direction tests."""
from math import log, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import ncx2, norm

from . import label_curvature as lc, overlap_power as op, spacing, survey_gate as gate
from .clock import HERE
from .test_thermal import MANIFEST, compare, saved
from ..unison_loom import balance, connection, reader, ruler


def test_direct_current_and_conditional_residual():
    key = 'L1-6092'
    data = op.receive(key,MANIFEST[key])
    D,X,Y,U = [data[k] for k in ('D','X','Y','U')]
    # Orthogonal projection in edge space via a different factorization.
    gradient = data['delta']@np.linalg.pinv(D).T
    assert np.allclose(gradient,op.potential(data))
    assert np.max(abs((X-gradient)@D.T))<1.e-11
    assert np.allclose(U@D.T,0.)
    q,V = np.linalg.eigh(U)
    assert q.min()>-1.e-10
    # In each eigenmode the common estimate has independent noise from Y-X.
    m = (((X@V)*6+(Y@V)*q)/(q+6))@V.T
    H = np.column_stack([np.ones(len(U)),data['n']])
    a,cov = op.contrast(X,Y,U,H)
    R = Y-X
    expected = np.zeros_like(cov)
    for row in m:
        F = H*row[:,None]
        expected += (V.T@F).T@((q+6)[:,None]*(V.T@F))
    assert np.allclose(cov,expected)
    assert np.allclose(a,[(m*R*h).sum() for h in H.T])
    assert np.allclose((6*np.eye(len(U))+U)@np.linalg.solve(U+6*np.eye(len(U)),U)-U,0.)


def test_power_confidence_limits():
    lo,hi = op.electric_interval(16,70.,.0125)
    assert ncx2.sf(70.,16,lo)==pytest.approx(.0125)
    assert ncx2.cdf(70.,16,hi)==pytest.approx(.0125)
    assert op.electric_interval(16,16.,.0125)[0]==0.
    # Invert the two concentration bounds at known positive power.
    a,b,t = 51.,.4,-log(.0125)
    tr,tr2 = 14*b,14*b*b
    half = 2*sqrt(t*(tr2+2*b*a))
    assert op.source_interval(a+tr+half+2*b*t,tr,tr2,b,.0125)[0]==pytest.approx(a/6)
    assert op.source_interval(a+tr-half,tr,tr2,b,.0125)[1]==pytest.approx(a/6)


@pytest.mark.parametrize('I,b',[(0.,0.),(0.,1.),(-1.2,.65),(.8,-.9),(3.,.04)])
def test_gate_and_affinity_from_densities(I,b):
    v = 1.5*(1+b*b)
    left = norm(loc=1.2-b*I/2,scale=sqrt(v))
    right = norm(loc=1.2+b*I/2,scale=sqrt(v))
    diff = norm(loc=I,scale=sqrt(6))
    mark = quad(lambda x:gate.pass_probability(x,b)*diff.pdf(x),-32.,32.)[0]
    independent = quad(lambda x:sqrt(left.pdf(x)*right.pdf(x)),-32.,32.)[0]
    assert 2*mark==pytest.approx(independent,abs=1.e-11)
    assert independent==pytest.approx(gate.affinity(I,b),abs=1.e-11)
    h = 1.e-4
    assert 2*(1-gate.affinity(I,h))/h**2==pytest.approx(I*I/6,abs=6.e-8)


def test_ruler_and_source_separation():
    for key in ['L1-6092','L2-9093']:
        info,tape,signs,_ = spacing.receive(HERE/'records'/key)
        coverage,v = gate.first(info,tape,signs)
        m = reader.layout(info)
        r = ruler.settings(info,tape['lo'][0],tape['hi'][0])
        good,charts = gate.eligible(info,r)
        assert len(set(v['edge']))==len(v['edge'])
        assert good[v['edge'],np.arange(len(v['edge']))].all()
        assert charts[v['edge'],v['chart']].all()
        assert coverage['lower']>0.
        assert len(np.unique(v['face']))==len(v['face'])
        # Trace the source schedule backwards rather than propagating ancestor sets.
        for e,ring in zip(v['edge'],r['ids'],strict=True):
            assert e not in ring
            for _,ids,_ in m.rings:
                for row in ids:
                    if e in row:
                        assert set(row).isdisjoint(ring)
            before = np.concatenate(m.visits).tolist()
            homes = set(m.pair[e])
            for j in reversed(before[:before.index(e)]):
                if homes.intersection(m.pair[j]):
                    assert j not in ring
                    homes.update(m.pair[j])
        # A separate spectral connection gives both loop answers and impulses.
        mesh = connection.Mesh(info)
        val,vec = np.linalg.eigh(ruler.ports.H[m.port])
        z = (tape['lo'][0]-tape['hi'][0])/sqrt(12)
        links = (vec*np.exp(1j*val*z[:,None])[:,None,:])@connection.adj(vec)
        loops = connection.channels(mesh.loops(links))
        corrected = (loops[r['faces'],2]+1j*loops[r['faces'],3])*np.exp(.5j*r['phase'])
        assert np.allclose(corrected,v['mean'])
        j = balance.observations(info,tape,signs)[2][0]
        _,field = mesh.step(links,np.zeros_like(links),j)
        assert np.allclose(connection.central(field)[v['edge']],v['I'])
        # Eliminating the loop outcomes cannot change the source forecast.
        _,trial = gate.first(info,dict(tape,rate=tape['rate']*0),signs)
        assert np.array_equal(v['I'],trial['I'])
        assert np.all(trial['y']==0.)


def test_label_erasure_changes_curvature_only_for_mixed_bearings():
    n = np.eye(3)
    I = np.array([1.,-1.5,.25])
    m = I*I/6
    q = lc.compare(n,I)
    assert q['erased_excess']==pytest.approx((m@np.roll(m,1))/6)
    for p in [np.diag([1.,1.,1.])[0:1].repeat(3,axis=0),n]:
        if np.allclose(p[0],p[1]):
            assert lc.compare(p,I)['erased_excess']==pytest.approx(0.)
        assert lc.compare(p,I*[1.,0.,0.])['erased_excess']==pytest.approx(0.)
        assert np.allclose(lc.half_scalar(p,I,step=.002),lc.half_scalar(p,I),atol=1.e-8,rtol=0.)
    # Full labelled information dominates forgetting the label.
    _,keep,drop = lc.metric(np.array([.03,-.35,.07]),n,I)
    assert np.linalg.eigvalsh(keep-drop)[0]>=-1.e-12
    assert np.trace(keep-drop)>0


def test_same_actual_marks_if_label_is_erased():
    for key in MANIFEST:
        info,tape,signs,_ = spacing.receive(HERE/'records'/key)
        cov,v = gate.first(info,tape,signs,True)
        selection = cov['selection']
        homes = selection['homes']
        D = balance.design(info)[0]
        stars = np.nonzero(D)[1].reshape(len(D),3)[homes]
        assert len(np.unique(stars))==3*len(homes)
        r = ruler.settings(info,tape['lo'][0],tape['hi'][0])
        good,_ = gate.eligible(info,r)
        where = {f:j for j,f in enumerate(r['faces'])}
        idx = np.array([where[f] for f in v['face']])
        assert good[stars,idx[:,None]].all()
        for j,k in enumerate(selection['chart_index']):
            words = {p for p,b in zip(r['path'],good[stars[j]].all(0),strict=True)
                     if b and p[2]=='015'[k]}
            assert len(words)==4
        re,im = tape['rate'][0,v['face'],2:].T
        phase = .5*r['phase'][idx]
        u = norm.cdf((re*np.sin(phase)+im*np.cos(phase))/sqrt(3))
        # The unlabelled reader records just membership in the union of
        # three disjoint admission windows and the same answer.
        y = r['x'][idx,1:]
        b = (op.angles(info,D)[stars]*y[:,None,:]).sum(axis=2)
        d = (tape['close'][0]-(tape['lo'][0]+tape['hi'][0])/2)[stars]
        offset = 3*u[:,None]-np.arange(3)
        hits = (offset>=0)&(offset<gate.pass_probability(d,b))
        assert np.array_equal(v['admit'],hits.any(axis=1))
        assert np.array_equal(np.floor(3*u).astype(int),selection['labels'])
        assert np.allclose(v['y'],re*np.cos(phase)-im*np.sin(phase))


def test_archive_calibration():
    compare(op.report(),saved('overlap_power'))
    compare(gate.report(),saved('survey_gate'))
    compare(gate.report(True),saved('labelled_gate'))
    compare(lc.report(),saved('label_curvature'))
