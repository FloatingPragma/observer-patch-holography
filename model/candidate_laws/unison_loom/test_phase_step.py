"""Independent phase, force and rate bounds using the delivered measurements."""
import json
import numpy as np
import pytest
from scipy.optimize import minimize_scalar

from . import phase_records as records, phase_step as phase, phase_optical as optical
from .latency import packet


def data(name):
    return json.loads((records.HERE/f'phase_{name}.json').read_bytes())


def test_phase():
    obs = records.group(2)
    table = data('step')['2']
    for mode in table:
        rows = phase.run(obs, mode)
        for group, entry in rows.items():
            stored = table[mode][group]
            assert entry['outer'] == stored['outer']
            for theta, r in entry['trials'].items():
                np.testing.assert_allclose(r['ratios'], stored['trials'][theta]['ratios'], atol=1.e-9)
        # The actual score at each cell edge must be in the inflated box.
        for z, x in phase.inputs(obs[0], mode):
            low, high = (-1, 1) if mode == 'step' else (0, 1)
            v, a = phase.cells(z, x, low, high, 80)
            for k in range(80):
                for offset in [0, .3, 1]:
                    t = low+(k+offset)*(high-low)/80
                    y = (z.imag*np.cos(t*x)+z.real*np.sin(t*x)).sum(axis=1)
                    assert np.all(abs(v[k]-y) <= a[k])
    # Independently reassemble the detector products in detector order.
    for d in obs:
        _, tape, _, _, o, c, *_ = packet(d.key)
        for ids, edges, backward in d.mesh.rings:
            signs = 1-2*backward.astype(int)
            old = (signs*c[:-1, edges]).sum(2)
            new = (signs*o[1:, edges]).sum(2)
            v = tape['rate'][:, ids]
            x, y = v[:-1, :, 2],v[:-1, :, 3]
            p, q = v[1:, :, 2],v[1:, :, 3]
            test = ((p*x+q*y)*np.sin(old/6)+(q*x-p*y)*np.cos(old/6))*np.sin(new/6)
            z, w = phase.inputs(d, 'step')[0]
            np.testing.assert_allclose(test,(z[:,ids]*np.exp(1j*w[:,ids]/3)).imag,atol=1.e-11)
    for lo, hi in table['step']['all']['outer']:
        assert not lo <= 0 <= hi
    assert table['gain']['all']['trials']['1.0']['tail'] < 1.e-5


def direct_products(key):
    # The weight also solves a tridiagonal system in increment coordinates.
    _, _, _, j, o, c, z, B = packet(key)
    t = len(j)-1
    D = np.eye(t)-np.eye(t,k=-1)
    u = np.linalg.solve(D@D.T+.25*np.eye(t), D@c[:t]-j[:t])
    force = z[:t]@B.T
    a = ((o[1:]-np.vstack([np.zeros_like(o[0]),o[1:-1]])-j[:t])*u).sum(1)
    b = -(force*u).sum(1)
    V = 3*np.diag((u*u).sum(1))
    V[1:,1:] += 3*np.diag((u[1:]*u[1:]).sum(1))
    cross = -3*(u[:-1]*u[1:]).sum(1)
    V += np.diag(cross,1)+np.diag(cross,-1)
    U = 39/25*np.einsum('ij,jk,ik->i',u,B@B.T,u)
    return a,b,V,U


def independent_profile(p, gamma):
    # Scale the positive gain logarithmically. Search each local minimum
    # and both limiting values without the polynomial stationary equation.
    a,B,V,F = p
    f = np.exp(-gamma*np.arange(B.shape[1]))
    b = B@f
    U = (F*f)@(F*f).T
    def cost(x):
        k = np.exp(x)
        r = a-k*b
        return r@np.linalg.solve(V+k*k*U,r)
    grid = np.linspace(-19,33,157)
    costs = np.array([cost(k) for k in grid])
    mins = 1+np.flatnonzero((costs[1:-1] <= costs[:-2]) & (costs[1:-1] < costs[2:]))
    return min([a@np.linalg.solve(V,a), b@np.linalg.solve(U,b)] +
               [minimize_scalar(cost, bounds=(grid[i-1],grid[i+1]),method='bounded').fun for i in mins])


def test_optical():
    keys = [records.name(l,k) for l,k in records.BOOKINGS if l == 2]
    samples = []
    for k in keys:
        view = direct_products(k)
        for v, w in zip(view, optical.products(k), strict=True):
            np.testing.assert_allclose(v,w,rtol=1.e-9,atol=1.e-7)
        samples.append(view)
    p = optical.project(optical.combine(samples))
    doc = data('optical')['L2-all']
    for case in doc['control'].values():
        assert independent_profile(p, case['gamma']) == pytest.approx(case['chi2'],abs=1.e-6)
    assert optical.outer(p) == doc['outer']
    # Check the cell certification against independently minimized points.
    for alpha, bounds in [(.05,doc['outer']),(.025,data('radius')['rates'])]:
        result = optical.outer(p,alpha)
        assert result == bounds
        (lo,hi), = result
        assert lo < 0 < .0001 < hi < .003
        for g in np.r_[np.linspace(-.05,.05,81),np.geomspace(.05,4,30),lo-1.e-6,hi+1.e-6]:
            if g < lo or g > hi:
                assert independent_profile(p,g) > -2*np.log(alpha)-1.e-6
    assert doc['control']['trial']['upper_p'] < 1.e-19
    assert doc['control']['steady']['upper_p'] > .5
