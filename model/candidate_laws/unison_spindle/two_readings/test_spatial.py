"""Check the overlapping circuits, electric rotation and covariance by separate calculations."""

import json

import numpy as np
import pytest

from ...chime import ports
from ...unison_loom import balance, connection, reader
from .. import clock_trial as trial
from . import panel, phase, response, spatial, spectrum


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    key = 'L2-7093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(base, key, entry)
    grid = reader.layout(info)
    return info, tape, h, grid, response.circuits(grid)


def translated_traces(grid, source):
    """Gaussian tilt in a single corner direction, via complex exponentials."""
    out = []
    for t in np.arange(13)*2*np.pi*np.sqrt(np.count_nonzero(source))/13:
        # Mean link under a shifted normal contrast, before taking the product.
        a = np.exp(-.5+1j*t*source)[:, None, None]
        mean = (np.eye(5)+(a-1)*ports.P[grid.port]+(a.conj()-1)*ports.Q[grid.port])
        values = reader.loops_and_gradient(grid, mean)[0]
        out.append(values[:, ::2].ravel())
    # At most six marked contacts, with a common absolute coefficient.
    coefficients = np.fft.fft(out, axis=0).real/13
    u = np.fft.fftfreq(13)*13/np.sqrt(np.count_nonzero(source))
    return np.column_stack((-(u**2)@coefficients/np.sqrt(2),
                            (u**4)@coefficients/np.sqrt(24)))


def test_adjacent_moments_and_inverse(archive):
    grid, chart = archive[-2:]
    m = spatial.calibration(grid)
    c = chart.turn.toarray()
    for i in [0, 9, 15, 63, 130]:
        pair = translated_traces(grid, c[i])
        np.testing.assert_allclose(pair, m[:, 2*i:2*i+2], atol=2.e-12, rtol=0.)
    assert np.linalg.norm(np.linalg.inv(m), np.inf) < 36
    blocks = m.reshape(grid.corners, 2, grid.corners, 2)
    order = np.arange(grid.corners)
    own = blocks[order, :, order, :]
    inv = np.linalg.inv(own)
    near = np.einsum('iab,ibjc->iajc', inv, blocks).reshape(m.shape)-np.eye(len(m))
    assert np.linalg.norm(near, np.inf) < .47
    # Distinct readings overlap only at adjacent corners before propagation.
    np.testing.assert_array_equal(np.any(blocks != 0, axis=(1, 3)), abs(c)@abs(c).T > 0)


def test_electric_calibration_and_time_order(archive):
    info, tape, hand, grid, chart = archive
    m = chart.turn.getnnz(axis=1)
    w = phase.weights(m)
    angular = 3*m[:, None]*(w**2+(1-w)**2)/(np.array([9., 4.])*9)
    np.testing.assert_allclose(angular, .25, rtol=0., atol=1.e-15)
    c = balance.loops(info, balance.design(info)[0])
    np.testing.assert_array_equal(chart.turn.sign().toarray(), c.T)
    gains = balance.observations(info, tape, hand)[2][:panel.WIDTH-1]
    np.testing.assert_array_equal(phase.signed_drive(info, grid), gains)
    _, electric, current, _ = phase.measure(info, tape, grid, chart)
    f = np.zeros(len(grid.port))
    theta, theta_j = np.zeros_like(w), np.zeros_like(w)
    for t in range(panel.WIDTH):
        for measured, angle in [(electric, theta), (current, theta_j)]:
            v = angle*np.array([-1/3, 1/2])
            a = tape['rate'][t]
            real = a[:, ::2]*np.cos(v)-a[:, 1::2]*np.sin(v)
            np.testing.assert_allclose(measured[t], real, rtol=0., atol=2.e-13)
        if t < panel.WIDTH-1:
            o = (tape['lo'][t+1]+tape['hi'][t+1])/2
            theta += (w*(tape['close'][t]@c)[:, None]+(1-w)*(o@c)[:, None])/3
            f += gains[t]
            theta_j += (f@c)[:, None]/3


def test_bookings_share_the_rings_but_not_the_slots(archive):
    base = trial.ROOTS['spindle']
    key = 'L2-8093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    info, tape, hand = trial.read(base, key, entry)
    grid = reader.layout(info)
    other, chart = archive[-2:]
    np.testing.assert_array_equal(grid.pair, other.pair)
    np.testing.assert_array_equal(grid.port, other.port)
    np.testing.assert_array_equal(response.circuits(grid).turn.toarray(), chart.turn.toarray())
    assert np.any(grid.slot != other.slot)
    gains = balance.observations(info, tape, hand)[2][:panel.WIDTH-1]
    np.testing.assert_array_equal(phase.signed_drive(info, grid), gains)
    with pytest.raises(AssertionError):
        phase.signed_drive(info, other)


def test_phase_identity_without_electric_noise(archive):
    info, tape, _, grid, chart = archive
    z = response.inputs(tape)[0]
    c = chart.turn.sign()
    mesh = connection.Mesh(info)
    links = reader.pulses(ports.H[grid.port], z)
    electric = np.zeros_like(links)
    theta = c.dot(z)
    gains = phase.signed_drive(info, grid)
    shifted = []
    for t in range(panel.WIDTH):
        y = connection.channels(mesh.loops(links))
        corrected = (y[:, 2]+1j*y[:, 3])*np.exp(.5j*theta)
        np.testing.assert_allclose(corrected.imag, 0., rtol=0., atol=5.e-13)
        if t < len(gains):
            links, electric = mesh.step(links, electric, gains[t])
            delta = c.dot(connection.central(electric))/3
            shifted.append(np.max(abs(corrected.real*np.sin(.5*delta))))
            theta += delta
    assert max(shifted) > .1
    assert phase.signed_tail(np.zeros(4))['tail'] is None


def test_decoder_covariance():
    rng = np.random.default_rng(8149)
    n, m = 11, 5
    x = rng.normal(size=(n, m, 2))
    inv = rng.normal(size=(2*m, 2*m))
    y = rng.normal(size=(n, panel.WIDTH, m, 2))
    weights, cov = spatial.weights(x, inv)

    def products(a):
        u = a.reshape(-1, 2*m)@inv.T
        return (response.columns(x).T@u.reshape(-1, 2)/(n*m)).ravel()

    calculated = np.array([products(row) for row in y.swapaxes(0, 1)])
    np.testing.assert_allclose(spatial.coefficients(weights, y), calculated, atol=1.e-13)
    # Explicit Jacobian by one-coordinate perturbations.
    j = np.stack([products(a) for a in np.eye(2*n*m)])
    np.testing.assert_allclose(3*j.T@j, cov, atol=1.e-13)
    result = spatial.mixed(calculated[1:], cov)
    assert result['df'] == 14
    pair = calculated[1:, 1:3]
    assert result['score'] == pytest.approx(np.sum((pair@np.linalg.inv(cov[1:3, 1:3]))*pair))
    u = spectrum.contributions(weights, y)
    held = spectrum.leave_one(u)
    for i, row in enumerate(held):
        keep = np.arange(n) != i
        decoded = (y[keep].reshape(-1, 2*m)@inv.T).reshape(n-1, panel.WIDTH, m, 2)
        expected = np.mean((x[keep]-x[keep].mean(axis=0))[:, None]*decoded, axis=(0, 2))
        np.testing.assert_allclose(row, expected, rtol=0., atol=1.e-13)
    assert len(spectrum.analyse(weights, y, cov, calculated)) == 5


def test_spectral_weights_and_wrapping():
    theta = np.linspace(0., np.pi, 251)
    c = np.cos(np.outer(theta, np.arange(8)))
    probe = np.array([16, -28, 8, 23, -23, -8, 28, -16])
    true = abs(np.exp(1j*np.outer(theta, np.arange(8)))@probe)**2
    np.testing.assert_allclose(c@spectrum.CHECKS['trace'][0], true, atol=1.e-10, rtol=0.)
    h = spectrum.CHECKS['order_seven'][0]
    np.testing.assert_allclose(c@h, 64*(1+c[:, 1])**7-1716, atol=2.e-11, rtol=0.)
    # Positive weights spread over the band, then tilted toward high frequency.
    p = np.arange(1., len(theta)+1)
    q = p*theta**2
    a = p@c/p.sum()
    b = q@c/q.sum()
    for name, (weight, pair) in spectrum.CHECKS.items():
        assert weight@np.column_stack((a, b))@pair > 0., name
    assert np.cos(1.1*np.pi) < np.cos(1.7*np.pi)
