"""Operational separation, fold ambiguity and an admissible synthetic control."""
import json

import numpy as np

from ..chime import ports
from ..unison_weave import algebra
from . import quotient as q, sweep as sw


def test_native_four_edge_tester():
    assert algebra.I**2 % 101 == 100
    assert algebra.ROOT**2 % 101 == 5
    assert algebra.Z**2 % 101 == (5+algebra.ROOT)*51 % 101
    assert algebra.TWIST**2 % 101 == (5-algebra.ROOT)*51 % 101
    assert algebra.Z*algebra.TWIST % 101 == algebra.ROOT
    witness = q.certificate()
    assert [witness[k]['determinant_mod_101'] for k in ('3','2')]==[15,80]
    for n,sl in [(3,slice(0,3)),(2,slice(3,5))]:
        rows = []
        for bits in witness[str(n)]['bits']:
            m = np.eye(5)
            for p,t in zip(q.PORTS[:-1],bits,strict=True):
                m = ports.pulse(p,t*np.pi/2)@m
            rows.append(m[sl,sl].T.ravel())
        rows = np.array(rows)
        x = ports.pulse(q.PORTS[-1], .63)[sl,sl]
        assert np.linalg.matrix_rank(rows)==n*n
        np.testing.assert_allclose(np.linalg.solve(rows,rows@x.ravel()),x.ravel(),atol=1e-12)


def test_wrapping_and_no_wrap_control():
    # The first two edges sum to a whole turn, cancelled in the third.
    raw = np.array([[.8,.8,-1.6]])*np.pi
    w, b, theta = sw.winding(raw)
    assert w[0] == 1 and sw.winding(-raw)[0][0] == -1
    for n in (6,3,2,1):
        # These closed lifts all give identical projected phases.
        phi = raw/n
        np.testing.assert_allclose(np.exp(1j*n*phi),np.exp(1j*theta),atol=1e-14)
        assert abs(phi.sum())<1e-14
        assert np.max(abs(n*phi)) > np.pi
        # On a genuinely short, single-winding path, only n=1 closes.
        assert bool(np.isclose(np.exp(1j*theta.sum()/n),1)) == (n==1)
    assert b.sum()==-1


def test_detector_branch_blindness():
    info,tape,_,_ = sw.receive(sw.HERE/'records'/'L1-6092')
    a = q.opening(info, tape)
    changed = {k:v.copy() for k,v in tape.items()}
    changed['lo'][0,0] += 4*np.pi/np.sqrt(q.S)
    b = q.opening(info, changed)
    np.testing.assert_allclose(a[:5], b[:5],atol=1e-10)
    c,s = sw.oriented(info)
    np.testing.assert_array_equal(c.sum(axis=1),0)
    assert np.all(abs(s)==1)


def test_all_panels_and_fifth_root_control():
    result = sw.run()
    receipt = json.loads((sw.HERE/'sweep.json').read_text())
    for key in ('L1','L2','shorter'):
        assert result[key]['histogram']==receipt[key]['histogram']
        assert result[key]['primitive']>0 and result[key]['folded_faces']>0
        assert min(v[0] for v in result[key]['fifth_root'])>0
    assert sum(t['first_folds'] for t in result['trials'].values())==39+136


def test_natural_port_comparison():
    from .period import contrasts, trial
    info,tape,_,_ = sw.receive(sw.HERE/'records'/'L2-8093')
    a,b,t = contrasts(info, tape)
    grid = q.layout(info)
    z = np.sqrt(q.S)*(tape['lo'][0]-tape['hi'][0])/2
    for corners,ids,back in grid.rings:
        for f, edges, reverse in zip(corners,ids,back,strict=True):
            for dt in [0.,.73,2*np.pi]:
                v = np.eye(5)
                for k,(e,r) in enumerate(zip(edges,reverse,strict=True)):
                    angle = (-1 if r else 1)*z[e]+(dt if k==len(edges)-1 else 0.)
                    v = ports.pulse(int(grid.port[e]),angle)@v
                expected = a[f]+b[f]*np.exp(1j*(t[f]+dt)*np.array([1,-1]))
                np.testing.assert_allclose(expected,[np.trace(v[:3,:3]),np.trace(v[3:,3:])],
                                           rtol=0,atol=1e-12)
    gains,_,_ = trial(info,tape)
    assert gains['half_turn'][0]>0 and abs(gains['full_turn'][0])<1e-10
