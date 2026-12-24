"""Audit the selected paths, common response derivative and global kernel."""
import json

import numpy as np
from scipy.linalg import expm

from ..chime import ports
from ..unison_weave.hands import paths
from .gauge import HERE, BOOKINGS, WINDOW, receive, design, adj


def test_path_and_sign_sensitivity():
    saved = json.loads((HERE/'gauge.json').read_text())
    for l,s in BOOKINGS:
        key = f'L{l}-{s}'
        info,tape,signs,_ = receive(HERE/'records'/key)
        samples = [r for r in paths(info,tape,signs!=0) if r.age>=5 and r.write<=WINDOW]
        assert len(samples) == saved['counts'][key] and all(r.crossings for r in samples)
        v = design(info, {k:tape[k] for k in ('lo','hi')}, signs!=0)
        assert [(r.end,r.write-1,r.start) for r in samples] == list(zip(v['end'],v['write'],v['origin']))
        assert np.all(v['sv']>1.e-9)
        assert np.linalg.matrix_rank(v['J'], tol=1e-9) == min(len(samples),12)
        for k,g in enumerate(ports.H):
            def probability(a):
                rotated = v['x'] @ expm(1j*a*g).T
                return abs(np.sum(rotated*v['y'].conj(),axis=1))**2
            np.testing.assert_allclose((probability(1e-5)-probability(-1e-5))/2e-5,
                                       v['J'][:,k], atol=1e-9, rtol=0)


def test_six_invisible_lifts_and_visible_off_kernel_change():
    rng = np.random.default_rng(709)
    def special(n):
        x = rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        v = x-adj(x)
        return expm(v-np.eye(n)*np.trace(v)/n)
    a,b,z = special(3),special(2),np.exp(.73j)
    def project(k,shift=0.):
        t = z*np.exp(1j*(np.pi*k/3+shift))
        out = np.zeros((5,5),complex)
        out[:3,:3] = (t**2*np.exp(-2j*np.pi*k/3))*a
        out[3:,3:] = (t**-3*(-1)**k)*b
        return out
    for k in range(6):
        np.testing.assert_allclose(project(k), project(0), atol=5e-14)
    assert np.linalg.norm(project(1,.05)-project(0)) > .1
