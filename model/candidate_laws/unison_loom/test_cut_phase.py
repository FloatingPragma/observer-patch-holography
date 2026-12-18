"""Direct tests of the measured phase, the invariant field and the alternative kinetic costs."""
import json
from itertools import product

import numpy as np
import pytest

from ..chime import ports, sphere
from ..unison_weave import law as weave
from . import balance, clock_fit, connection as cn, cut_phase as cut, hand_centre as hc


def test_energy_derivative():
    info, *_ = cut.packet("L1-7092")
    D = balance.design(info)[0]
    G = np.linalg.pinv(D @ D.T, hermitian=True)
    P = D.T @ G @ D
    a = np.asarray(info['initial_loads'])-1
    seed = np.random.default_rng(625)
    e, v = seed.normal(size=(2, D.shape[1]))
    d, m = .43, .012
    def kinetic(x):
        return x @ x/36+(d-1/3)*np.linalg.norm(P @ x)**2/12+m*np.linalg.norm(a+D @ x)**2
    step = e/3+(d-1/3)*P @ e+12*m*D.T @ (a+D @ e)
    h = 1.e-5
    assert 6*(kinetic(e+h*v)-kinetic(e-h*v))/(2*h) == pytest.approx(step @ v, abs=1.e-7)
    np.testing.assert_allclose(D @ (np.eye(len(P))-P), 0., atol=1e-12)


def direct(key, theta, drift, price):
    """Evolve changed matrices throughout, using cyclic loop derivatives and the actual endpoints."""
    info, tape, signs, j, *_ = cut.packet(key)
    mesh = cn.Mesh(info)
    D = balance.design(info)[0]
    G = np.linalg.pinv(D @ D.T, hermitian=True)
    visits, pairs, indices, port = weave.setup(info)
    codes = sphere._codes(info).reshape(len(visits), -1, 3).astype(int)
    psi = np.tile(weave.PLUS, (len(visits), 1))
    e = np.zeros((len(indices), 5, 5), complex)
    ordinary = e.copy()
    result = []
    for t, flux in enumerate(j[:cut.WINDOW]):
        z = (tape['lo'][t]-tape['hi'][t])*np.sqrt(1/3)/2
        a = np.expm1(1j*z)[:, None, None]
        pulse = np.eye(5)+a*ports.P[port]+a.conj()*ports.Q[port]
        if t == 0:
            links = control = pulse
        psi[:, 3:] *= np.exp(-1j*theta)
        for (i, k), edge in zip(pairs, indices, strict=True):
            left = pulse[edge] @ psi[i]
            right = pulse[edge].conj().T @ psi[k]
            word = codes[i, t, visits[i].index(k)]
            if flux[edge] and abs(word//27-word//9 % 3) == 1:
                left, right = links[edge].conj().T @ right, links[edge] @ left
            psi[i], psi[k] = left, right
        active = np.flatnonzero(signs[t])
        result.extend(abs((weave.TEST[active % 2].conj()*psi[active]).sum(1))**2)
        psi[active] = weave.PLUS
        control, ordinary = mesh.step(control, ordinary, flux)
        e = e+flux[:, None, None]*cn.Y-mesh.force(links)/3
        q = D @ cn.central(e)
        extra = D.T @ ((drift-1/3)*G @ q+12*price*(q+info['initial_loads']-1))
        links = links @ cn.drift(e+3*extra[:, None, None]*cn.Y)
        np.testing.assert_allclose(e, ordinary, rtol=0, atol=1e-9)
        np.testing.assert_allclose(mesh.loops(links), mesh.loops(control), rtol=0, atol=1e-9)
    return np.array(result)


def test_same_fields_different_signs():
    for key in ["L1-6092", "L2-7093"]:
        d, design = cut.readings(key)
        for theta, drift, price in [(.51, .0, .0), (.7, .45, -.031)]:
            p = direct(key, theta, drift, price)
            phase = np.array([theta, drift-1/3, 10*price]) @ design
            np.testing.assert_allclose(clock_fit.plus(d, phase), p, rtol=0, atol=1e-9)
            np.testing.assert_allclose(clock_fit.plus(d, phase+2*np.pi*design[2]), p,
                                       rtol=0, atol=1e-9)
            assert np.max(abs(p-clock_fit.plus(d, d['age']*theta))) > .1
            single, paths, _ = hc.sample(key)
            mask = (d['hops'] == 1) & (d['write'] > 1)
            np.testing.assert_array_equal(single, d[mask])
            np.testing.assert_allclose(paths['actual']-paths['transverse'], design[1, mask]/3,
                                       rtol=0, atol=1e-11)


def test_boxes():
    d, x = cut.readings('L1-8092')
    rows = np.array([[.4, .22, -.05, .01, .01, .04], [6.26, -.955, .1, .2, .03, .15],
                     [.53, .36, 0., .004, .003, .005]])
    centre, upper = cut.cells(d, x, rows)
    for signs in product([-1, 0, 1], repeat=3):
        for i, row in enumerate(rows):
            theta, drift, extra = row[:3]+row[3:]*signs
            p = clock_fit.plus(d, theta*d['age']+(drift-1/3)*x[1]+extra*x[2])
            ll = np.log(np.where(d['plus'], p, 1-p)).sum()
            assert ll <= upper[i]
            if signs == (0, 0, 0):
                assert ll == pytest.approx(centre[i])


def test_archive_and_clock_controls():
    keys = [f'L{l}-{s}' for l, s in cut.BOOKINGS if l == 2]
    items = [hc.sample(k) for k in keys]
    ref = json.loads((cut.HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    for name, count in [('forward', 714), ('back', 625)]:
        report = hc.panel(items, name, ref)
        assert report['n'] == count
        gain = report['log_gain_lower']
        assert gain['actual'] < 0
        assert min(gain[x] for x in ('transverse', 'bypass', 'stop', 'opposite')) > np.log(1000)
    rows = [cut.readings(k) for k in keys]
    d = np.concatenate([r[0] for r in rows])
    x = np.hstack([r[1] for r in rows])
    assert (len(d), int(d['survived'].sum()), int((x[2] == 0).sum())) == (5272, 1908, 1743)
    # A coarser enclosure still separates zero field response from zero local cost.
    use = d['survived']
    blind = use & (x[2] == 0)
    first = cut.profile(d[blind], x[:2, blind], ref, depth=2)
    a, b, m = cut.profile(d[use], x[:, use], ref, first+[[-np.pi, np.pi]], depth=3)
    assert a[0] < np.pi/6 < a[1]
    assert 0 < b[0] < 1/3 < b[1] < .6
    assert -.3 < m[0] < 0 < m[1] < .3
