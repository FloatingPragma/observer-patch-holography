"""Independent matrix fits, positions of the returning currents and continuous tests."""
from itertools import product

import numpy as np
from scipy.sparse import csr_matrix

from . import balance, charge_clock, meter_hand as mh, reader, ring_memory as ring
from .latency import packet
from .load_signal import Visits


def test_fit_against_all_unknown_loop_means():
    """Solve for the arbitrary traces themselves with no mode decomposition."""
    info, _, _, f, o, c, z, B = packet('L1-6092')
    n = 3
    y = (o[1:n+1]+c[:n])/2
    t = np.array([3, 0, 3, 2, 1, 3, 2])
    path = np.zeros((len(t), len(B)))
    path[0, :3] = [1, -1, 1]
    path[1, 2] = 1
    path[2] = -path[0]
    path[3, :2] = [1, 1]
    path[4, 1] = -1
    path[5, 0] = 1
    paths = csr_matrix(path)
    measured, variance = mh.smooth(paths, t, f, y, z, B)
    L = np.tri(n)
    known = L @ f[:n]
    drive = -np.kron(L, B/3)
    matrix = drive.T @ drive/1.5+np.eye(drive.shape[1])/(3*13/25)
    rhs = drive.T @ (y-known).ravel()/1.5+z[:n].ravel()/(3*13/25)
    means = np.linalg.solve(matrix, rhs)
    prefix = np.column_stack([path*(t > i)[:, None] for i in range(n)])*5/18
    gain = prefix @ drive
    covariance = gain @ np.linalg.solve(matrix, gain.T)
    expected = prefix @ (known.ravel()+drive @ means)
    np.testing.assert_allclose(measured, expected, atol=1e-12)
    np.testing.assert_allclose(variance, covariance.diagonal(), atol=1e-12)
    r = mh.shared(paths, t)
    weight = 1/(t+1.)
    np.testing.assert_allclose(r, 1.5*abs(prefix) @ abs(prefix).T @ weight/weight)
    assert np.linalg.eigvalsh(np.diag(r)-covariance).min() > -1.e-12
    exact = known.ravel()+drive @ z[:n].ravel()
    fit, _ = mh.smooth(paths, t, f, exact.reshape(y.shape), z, B)
    np.testing.assert_allclose(fit, prefix @ exact, atol=1e-12)


def test_gain_bounds_with_fixed_centre_weights():
    data = mh.sample('L1-8092', .53)
    age, outcome, z, guide, reading, v, r, reference = data
    boxes = np.array([[.6, .9, .02, .014], [5., -2., .03, .04], [1., 0., .1, .06]])
    score, lower = mh.bound(data, boxes)
    def penalty(x):
        return .25+r*x**2*abs(z)**2*np.exp(v*x**2)
    for i, (angle, rate, dt, dk) in enumerate(boxes):
        trial = z*np.exp(-1j*(age*angle+rate*guide))
        bet = (reference-trial.real)/penalty(rate)
        for x, y in product([-1., 0., 1.], repeat=2):
            k = rate+y*dk
            turn = (angle+x*dt)*age+k*reading
            value = (z.real*np.cos(turn)+z.imag*np.sin(turn))*np.exp(v*k*k/2)
            result = bet @ (outcome-value)-.5*penalty(k) @ (bet**2)
            assert result >= lower[i]-1.e-9
            if x == y == 0:
                np.testing.assert_allclose(result, score[i], atol=1.e-9)


def test_two_schedules_and_memory():
    for key in ['L1-6092', 'L2-7093']:
        info, tape, signs, f, o, c, z, B = packet(key)
        d, _ = charge_clock.read(key, 24)
        paths = mh.routes(Visits(key), d)
        other = mh.routes(Visits(key, reverse=True), d)
        assert not (other-paths).nnz
        D = balance.design(info)[0]
        np.testing.assert_array_equal(paths @ D.T, np.eye(len(D))[d['origin']] -
                                      np.eye(len(D))[d['end']])
        predicted = reader.replay(info, tape, signs, stop=24)
        loops = predicted['loop']
        g = (2*loops[:, :, 1]-3*loops[:, :, 3])/5
        a, b = ring.local(f[:len(g)], g, B)
        expected = 5/18*predicted['electric'].cumsum(axis=0)
        np.testing.assert_allclose(a+b, expected, atol=1.e-9)
        np.testing.assert_allclose(b @ D.T, 0., atol=1.e-11)
        assert np.max(abs(b)) > 1
        # The impulse on the firing write must never enter the carried phase.
        k = d['write']-1
        read = mh.integral(paths, k, predicted['electric'])
        np.testing.assert_allclose(read, (paths.multiply(np.vstack([0*a[:1], a+b])[k]))
                                   .sum(axis=1).A1, atol=1.e-9)


def test_support_and_invariance():
    for key, counts in [('L1-6092', [116]), ('L2-6093', [472, 480])]:
        info, *_, B = packet(key)
        C = np.sign(B)
        D = balance.design(info)[0].astype(np.int64)
        p = 1_000_003
        proj = ring.projector(C)
        np.testing.assert_array_equal(D @ proj % p, 0)
        np.testing.assert_array_equal(proj @ C.astype(np.int64) % p, C.astype(np.int64) % p)
        assert ring.reach(info)['nonzero'] == counts
        alt = ring.projector(-C[:, ::-1], 999_983)
        np.testing.assert_array_equal(alt != 0, proj != 0)


def test_meter_profiles():
    ref = .5253441048502933
    keys = [f'L{l}-{s}' for l, s in mh.BOOKINGS if l == 2]
    joint = mh.pool([mh.sample(k, ref, 'joint') for k in keys])
    assert len(joint.age) == 5272
    clock, field = mh.profile(joint, depth=3)
    assert 0. < clock[0] < np.pi/6 < clock[1] < 1.
    assert 0. < field[0] < 1. < field[1] < 2.
    for mode in ('charge', 'rings'):
        data = mh.pool([mh.sample(k, ref, mode) for k in keys])
        assert mh.profile(data, depth=5) is None
