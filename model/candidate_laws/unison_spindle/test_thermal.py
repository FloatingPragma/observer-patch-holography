"""Independent readings, detector controls and the two-coordinate uncertainty test."""
import json
from math import pi, sqrt

import numpy as np
import pytest

from ..unison_loom import balance, connection
from . import clock, extraction, joint_meter, spacing, thermal
from .clock import HERE


def saved(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


MANIFEST = saved('manifest')


def compare(a, b):
    if isinstance(b, dict):
        assert set(a) == set(b)
        for key, value in b.items():
            compare(a[key], value)
    elif isinstance(b, float):
        assert a == pytest.approx(b, rel=3.e-6, abs=2.e-8)
    elif isinstance(b, list):
        for x, y in zip(a, b, strict=True):
            compare(x, y)
    else:
        assert a == b


def direct(info, tape, signs, basis):
    """Independent matrix transport using the alternate implementation."""
    mesh = connection.Mesh(info)
    flux = balance.observations(info, tape, signs)[2]
    law = spacing.reader.layout(info)
    phase = (tape['lo'][0]-tape['hi'][0])/sqrt(12)
    h = spacing.ports.H[law.port]
    val, vec = np.linalg.eigh(h)
    links = (vec*np.exp(1j*val*phase[:, None])[:, None]) @ connection.adj(vec)
    field = np.zeros_like(links)
    out = []
    for t in range(min(len(signs), 24)):
        loops, grad = mesh.evaluate(links)
        o = (tape['lo'][t]+tape['hi'][t])/2-connection.central(field)
        g = tape['rate'][t]-connection.channels(loops)
        links, field = mesh.step(links, field, flux[t], grad)
        z = (2*g[:, 1]-3*g[:, 3])/5
        out.extend([o@basis['P'], (z*basis['sgn'])@basis['V']/np.sqrt(basis['alpha']),
                    (tape['close'][t]-connection.central(field))@basis['P']])
    return np.array(out)/sqrt(3)


def design(k, alpha, t):
    # Solve the angular difference equation with two arbitrary initial displacements.
    M = np.array([[1-(k/3)**2, 1/3], [-k*k/3, 1]])
    H = np.array([[0., 1.], [k/sqrt(alpha), 0.], [-k*k/3, 1.]])/sqrt(3)
    B = np.vstack([H@np.linalg.matrix_power(M, j) for j in range(t)])
    Q = thermal.field.quiet(k)
    assert abs(np.linalg.det(Q)-9) < 1.e-10
    assert np.allclose(M@Q@M.T, Q)
    return B@np.linalg.cholesky(Q)


@pytest.mark.parametrize('key', MANIFEST)
def test_observables(key):
    info, tape, signs, _ = spacing.receive(HERE/'records'/key)
    b, residual = thermal.band_inputs(info, tape)
    separate = direct(info, tape, signs, b)
    np.testing.assert_allclose(separate, residual, atol=1.e-8, rtol=0.)
    past = saved('thermal')['panels'][key]
    for band, row in zip(thermal.BANDS, past['bands'], strict=True):
        k, alpha = b['k'][band][0], b['alpha'][band][0]
        U = design(k, alpha, len(residual)//3)
        p = np.linalg.lstsq(U, separate[:, band], rcond=None)[0]
        np.testing.assert_allclose(p@p.T, row['gram'], atol=2.e-8, rtol=0.)
        # Passive extraction must account for both signal and noise.
        eta, mu = extraction.fractions(k, alpha, thermal.NOMINAL)
        scale = 1/(6*np.tanh(row['theta']/(2*thermal.NOMINAL)))
        assert abs(scale*(U[0]@U[0])-eta) < 1.e-12
        assert abs(scale*(U[1]@U[1])-mu) < 1.e-12
        for f in (eta, mu):
            mix = np.array([[sqrt(1-f), -sqrt(f)], [sqrt(f), sqrt(1-f)]])
            assert np.allclose(mix.T@mix, np.eye(2))
    data = extraction.result(key, MANIFEST[key])
    compare(data, saved('extraction')[key])
    assert data['comparisons']['passive']['loss'] > 50
    assert data['restoration_squared'] > 0
    with pytest.raises(ValueError):
        extraction.fractions(b['k'], b['alpha'], 2*pi/np.log(3))


def test_thermal():
    data = thermal.report()
    compare(data, saved('thermal'))
    result = data['groups']['L2']['projected']
    assert result['results']['vacuum']['lower_tail'] < 1.e-15
    assert result['results']['ordinary']['minimum_power'] == 22
    assert result['results']['one_turn']['minimum_power'] == 259
    assert data['signs'] == 7425 and data['minimum_power'] == 22
    a, b = data['ordinary_u']
    assert .47 < a < thermal.NOMINAL < b < .481
    d = np.concatenate([clock.observations(k, spec['receipts'])
                        for k, spec in MANIFEST.items() if k.startswith('L2')])
    nominal = clock.score(d, clock.LOW, clock.LOW*clock.RHO)
    for x in np.linspace(0., 2*pi, 161):
        if not a <= x/np.log(3) <= b:
            assert clock.score(d, x, x*clock.RHO) < nominal+np.log(.025)
    for k, entry in data['panels'].items():
        assert entry['speed'] < 1 < entry['same_turn'] < entry['split_turn']


def test_joint():
    data = joint_meter.report()
    compare(data, saved('joint_meter'))
    omega = np.array([[0., 1.], [-1., 0.]])
    for name, layout in data['levels'].items():
        assert layout['repeat']['vacancies'] and layout['repeat']['doubles']
        assert layout['volume']['primitive_probability'] < 1.e-17
        assert layout['balanced']['ordinary']['lower_tail'] < .001
        for row in layout['bands']:
            U = design(row['k'], row['alpha'], row['horizon'])
            t = 2*np.arcsin(row['k']/6)
            c = 1/np.tanh(t/(2*thermal.NOMINAL))
            # Full Hermitian oscillator output test on the column space.
            Q, R = np.linalg.qr(U)
            largest = np.linalg.eigvalsh(R@(c*np.eye(2)+1j*omega)@R.T)[-1]
            assert abs(largest/6-row['ordinary']) < 1.e-8
            assert row['q']-1 < largest/6 <= row['q']
            assert row['next_failure'] == row['horizon']+1
            # Exact matching witness in the admitted class, including the orthogonal noise.
            kappa = 1/(6*row['q'])
            den = np.linalg.inv(U.T@U)
            added = den-kappa*c*np.eye(2)
            assert np.linalg.eigvalsh(added+1j*kappa*omega).min() > 0
            discrepancy = U@(added+kappa*c*np.eye(2))@U.T-Q@Q.T
            assert abs(discrepancy).max() < 1.e-12
