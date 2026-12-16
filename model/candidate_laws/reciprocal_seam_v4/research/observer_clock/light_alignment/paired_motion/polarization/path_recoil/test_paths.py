"""Check the real-step convention, occupied comparison and experimental inverse."""

from itertools import combinations

import numpy as np
import pytest
from scipy.linalg import expm

from ... import survey
from .. import motion, transport
from ..fixed_fork import fork
from ..rotated_chart import chart
from . import comparison, counter, experiment, flight, recoil, tracking, visits


@pytest.fixture(scope="module")
def observed():
    ports = transport.build(survey.recover(), True)
    centre, = np.flatnonzero(ports.reports == 5854)
    return chart.restrict(ports, centre, chart.actions(ports))


@pytest.fixture(scope="module")
def small():
    ports = transport.build(survey.recover(), False)
    n = len(ports.reports)
    actions = chart.actions(ports)
    choices, = np.where((ports.targets[:n] < n).all(axis=1))
    centre = next(i for i in choices if len(chart.component(ports, int(i), actions)[0]) == 17)
    return chart.restrict(ports, int(centre), actions)


def close(x, y, tol=1e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def test_orientation_and_endpoint_gauge(observed):
    ports, _ = observed
    k = experiment.TEST["spatial"]
    d = counter.coupled(ports, k)
    phase = np.tile(np.exp(1j*(ports.positions @ k)), 4)
    expected = ports.operator().multiply(phase.conj()[:, None]).multiply(phase)
    plain = counter.coupled(ports, k, endpoint=True)
    assert np.max(abs(plain-expected)) < 1e-12
    assert np.max(abs(plain-d)) > 1e-4
    assert np.max(abs(d.conj().T-counter.coupled(ports, k, reverse=True))) < 1e-12
    close(counter.ruler(ports), np.diag([.017730560545, .069773039181, .069773039181]))
    # A finite difference on every realized step tests the derivative independently.
    s = counter.constant(ports)
    for i, row in enumerate(counter.ruler(ports)):
        e = np.eye(3)[i]/8192
        diff = counter.coupled(ports, e)-counter.coupled(ports, -e)
        close(4096j*s.conj().T @ (diff @ s), row[i]*transport.AXES[i], 4e-10)


def test_dark_pair_and_ambiguous_grid(observed):
    ports, _ = observed
    k = 2*experiment.TRAIN["y"]
    low, high, rho = tracking.sample(ports, k)
    assert low > .006 and high-low > .0002 and rho < 1e-8
    with pytest.raises(ValueError, match="dark"):
        counter.resolve(ports, k)
    with pytest.raises(ValueError, match="continuous"):
        tracking.envelope(np.array([[.002, .003, .99]]), .0006)
    with pytest.raises(ValueError, match="projection"):
        tracking.envelope(np.array([[.002, .003, .01]]), .0001)


def test_signed_inversion_and_folding():
    for value in (.022, -.023, .037):
        h = np.array([[-value, .005], [.005, value]])
        record = recoil.series(h, np.random.default_rng(42))
        result = recoil.invert(record["loaded"], record["pulse"])
        assert recoil.contains(result["bias"], value)
        assert recoil.contains(result["energy"], np.hypot(value, .005))
        assert recoil.contains(result["rate"], .005)
        with pytest.raises(ValueError, match="signed"):
            recoil.invert(record["loaded"], [0, 0])
    with pytest.raises(ValueError, match="fold"):
        recoil.unfold(np.zeros(7))
    with pytest.raises(ValueError, match="fold"):
        recoil.unfold(motion.COPIES*np.sin(.4*recoil.STOPS)**2)


def test_occupied_release_pulse_and_spectators(small):
    ports, _ = small
    k = experiment.TEST["spatial"]
    plane = counter.resolve(ports, k)
    q = counter.coupled(ports, k)
    m = .029
    h = transport.hamiltonian(q, (-m, m)).toarray()
    eigen, frames = np.linalg.eigh(h)
    n = len(eigen)//2
    spectator = frames[:, :n-2]
    s = counter.constant(ports)
    # Anchor the low modes by projection of each constant pair, using
    # eigenvectors of the full generator instead of singular vectors of Q.
    low = frames[:, n-2:n+2]
    separate = []
    for chunk in np.vsplit(low, 2):
        u, _, vh = np.linalg.svd(chunk @ (chunk.conj().T @ s), full_matrices=False)
        separate.append(u @ vh)
    a, b = separate
    first = np.vstack((a, 0*a))
    extra = np.vstack((0*b, b))
    readers = np.kron(np.eye(2), s) @ comparison.detectors().T
    for t in (23, 46):
        release = expm(-1j*t*h)
        blank = release @ np.column_stack((spectator, first))
        background = np.sum(abs(readers.conj().T @ blank)**2, axis=1)
        addition = np.mean(abs(readers.conj().T @ release @ extra)**2, axis=1)
        close(comparison.rates(plane, m, t), [background, background+addition])

    # The probability that both B seats are occupied is the sum of
    # squared three-particle minors over the remaining A seat.
    block = plane.generator(m)
    u = expm(-1j*recoil.TIME*block)
    h2 = np.array([[-m, plane.rate], [plane.rate, m]])
    v = expm(-1j*recoil.TIME*h2)
    for phase in (1, 1j, -1j):
        acting = u @ np.diag([1, 1, phase, phase]) @ u
        direct = v @ np.diag([1, phase]) @ v
        for tag in (2, 3):
            p = sum(abs(np.linalg.det(acting[np.ix_([i, 2, 3], [0, 1, tag])]))**2
                    for i in (0, 1))
            close(p, abs(direct[1, 0])**2)


def test_pair_and_detector_by_minor_enumeration():
    rng = np.random.default_rng(18)
    u = np.linalg.qr(rng.normal(size=(11, 2))+1j*rng.normal(size=(11, 2)))[0]
    mask = np.arange(len(u)) % 3 == 2
    rates = np.zeros(3)
    for a, b in combinations(range(len(u)), 2):
        rates[2-int(mask[a])-int(mask[b])] += abs(np.linalg.det(u[[a, b]]))**2
    close(flight.pair(u, mask), rates)
    result = flight.compare(u, u, mask, rng, rates)
    assert result["separated"]
    assert abs(result["forecast"]["split"]-rates[1]) < result["forecast"]["width"]
    identity = np.eye(4)[:, :2]
    same = flight.compare(identity, identity, np.array([1, 0, 1, 0], bool), rng, [0., 1., 0.])
    assert not same["separated"]


def test_free_flight_with_a_paid_change(small):
    ports, images = small
    record = flight.trial(ports, images, 11)
    assert record["work"]["increment"] > 0
    close(record["rotation"]["sign"]/motion.COPIES, [1, 0, 1], 1e-5)
    assert all(v["separated"] for v in record["readings"].values())
    native = fork.Fork(15, None).native(8)
    assert native["edges"] == 18 and native["at_stop"] == 0
    assert .95 < native["forward"] < .96


def test_paid_phases_on_every_input():
    from ..paid_path import compiler, path
    rng = np.random.default_rng(16)
    n = 6
    u = np.linalg.qr(rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)))[0]
    device = path.Line(n, 2)
    schedule = visits.routing(u)
    matrices = []
    for changed in (False, True):
        complete = compiler.execute(device, schedule, longer=changed)
        matrices.append(complete)
        for col, (a, b) in enumerate(device.words):
            words = np.zeros((n, n), complex)
            words[a, b] = words[b, a] = 1.
            visits.apply(words, schedule, longer=changed)
            close(words[np.triu_indices(n, 1)], complete[:, col])
            close(words, words.T)
            visits.apply(words, schedule, inverse=True, longer=changed)
            close(words[np.triu_indices(n, 1)], np.eye(len(device.words))[:, col])
    assert np.max(abs(abs(matrices[0])**2-abs(matrices[1])**2)) > .01


def test_mixed_and_spatial_charged_prediction(small):
    ports, _ = small
    result = experiment.trial(ports, 1597151118)
    assert recoil.contains(result["bias"], 1/36)
    for group in result["tests"].values():
        assert recoil.contains(group["audit"]["implied"], 1/36)
        assert recoil.contains(group["offset"]["implied"], 1/36)
        assert not recoil.contains(group["offset"]["voltage"], 0.)
        for row in group["trials"].values():
            predicted = row["forecast"]
            error = predicted["error"]
            assert np.max(abs(row["signal"]-predicted["signal"])) < error
            assert np.max(abs(row["control"]-predicted["signal"])) > error
