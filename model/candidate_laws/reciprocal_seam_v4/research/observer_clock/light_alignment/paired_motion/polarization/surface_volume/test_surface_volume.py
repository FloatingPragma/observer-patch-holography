"""Check the location code, boundary loss and free limit independently."""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm

from ... import survey
from ...bulk import repeat
from .. import transport
from ..path_recoil import counter, experiment
from ..rotated_chart import chart
from . import boundary, coincidence, continuum, metric, reader, slab


@pytest.fixture(scope="module")
def data():
    return survey.recover()


def close(a, b, tol=1e-11):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def test_ruler_without_volume_inputs(data):
    source = survey.screen_inputs.read()
    # The contact fit does not need registration order, pair phases or later frames.
    minimal = dict(signs=source["signs"], pairs=source["pairs"][:1], routes=source["routes"])
    pairs, marks = metric.joined(minimal)
    np.testing.assert_array_equal(pairs, data.labels[data.terminals])
    np.testing.assert_array_equal(marks-marks[0], reader.addresses(data, True))
    stats = metric.moments(pairs, marks)
    assert stats["p"] == .25 and stats["full"] == 933
    actual = metric.compare(source, marks, stats)
    close(actual["gram"], repeat.BASIS @ repeat.BASIS.T)
    close(actual["optical_ratio"], 3., 1e-8)
    for key in ("first", "later", "reversed_first", "reversed_later"):
        assert actual[key] < 6e-11
    assert actual["distances"] < 2e-8
    assert actual["wrong_order"] > .9
    assert actual["uniform"] > 90 and actual["all_starts"] > 40
    for t in (0., .5, 1., 3., 11.):
        trial = metric.ruler(stats["double"]+t*stats["single"], actual["unit"])
        close(8*trial[0, 0]-5, t)
    with pytest.raises(ValueError, match="planar"):
        metric.planar(metric.ruler(stats["all_starts"], actual["unit"]), marks)


def test_matching_kernel_and_leaf_decoder(data):
    ends = data.terminals
    pts = reader.addresses(data, True)
    np.testing.assert_array_equal(pts, reader.addresses(data, False))
    census = reader.census(data, pts)
    assert census["square"] >= 23 and census["alternatives"].bit_length() == 75
    assert census["missing"] == 10630
    tree, saved = coincidence.forest(ends)
    assert len(tree) == 1148 and len(saved) == census["missing"]
    marks = np.arange(len(ends)) % 13
    totals = coincidence.marginals(ends, marks)
    np.testing.assert_array_equal(coincidence.reconstruct(ends, totals, marks[saved]), marks)
    with pytest.raises(ValueError, match="Incomplete"):
        coincidence.reconstruct(ends, totals, marks[saved][1:])
    totals[0] += 1
    with pytest.raises(ValueError, match="Incompatible"):
        coincidence.reconstruct(ends, totals, marks[saved])
    # Compute ranks of the actual incidence blocks without the graph formula.
    rank, rectangles = 0, 0
    for h in np.unique(pts[:, 0]):
        sites, table = np.unique(ends[pts[:, 0] == h], return_inverse=True)
        a, b = table.reshape(-1, 2).T
        matrix = np.zeros((len(sites), len(a)))
        matrix[a, np.arange(len(a))] = matrix[b, np.arange(len(b))] = 1.
        rank += np.linalg.matrix_rank(matrix)
        links = np.zeros((len(sites), len(sites)), int)
        links[a, b] = 1
        common = np.triu(links @ links.T, k=1)
        rectangles += (common*(common-1)//2).sum()
    assert rank == 1148 and rectangles == census["rectangle"]["count"]
    idx = census["rectangle"]["indices"]
    values = data.optics[idx, 2].reshape(2, 2)
    close((values**2).mean(axis=1), [.5, 132.5], 1e-7)


def test_boundary_energy_without_interpolating_the_propagator(data):
    parent = transport.build(data, False)
    i, = np.flatnonzero(parent.reports == 5854)
    small, _ = chart.restrict(parent, i, chart.actions(parent))
    for k in (np.zeros(3), experiment.TEST["spatial"]):
        v, mask, _ = boundary.waves(parent, small, k)
        q = counter.coupled(parent, k)
        outside = (q @ (q.conj().T @ v))[~mask]
        # An eigenvector of E is one of E squared. The component
        # outside the original support alone lower-bounds the residual.
        assert np.linalg.norm(outside) > .01
        if not np.any(k):
            original = counter.constant(parent)
            close(np.linalg.norm(original.conj().T @ v)**2, 299/11778)
            close(np.linalg.norm(q.conj().T @ original), 0.)


def test_return_on_direct_spectral_columns(data):
    ports = transport.build(data, True)
    n = len(ports.reports)
    actions = chart.actions(ports)
    centres = np.flatnonzero((ports.targets[:n] < n).all(axis=1))
    first = next(i for i in centres if len(chart.component(ports, int(i), actions)[0]) == 17)
    star, _ = chart.restrict(ports, int(first), actions)
    v = star.packet(star.reports[0])
    mask = abs(v) > 0
    q = counter.coupled(star, experiment.TEST["spatial"])
    mass = 1/36
    record = boundary.release(q, mass, ports.limit, v, mask, np.random.default_rng(16))
    u, s, _ = np.linalg.svd(q.toarray())
    e = np.hypot(s, mass)
    weight = abs(u.conj().T @ v)**2
    close(record["mean"], weight @ e)
    close(record["spread"]**2, weight @ (e-weight @ e)**2)
    for t, row in record["stops"].items():
        y = u @ (np.exp(-1j*t*e)*(u.conj().T @ v))
        close(row["rates"][0], abs(np.vdot(v, y))**2)


def test_two_face_shifts_on_all_modes_of_a_finite_torus(data):
    pattern, stats = repeat.recover(data, False)
    assert stats["complete"] == 933 and stats["second"] == 0
    n = 5
    sites = np.array(list(product(range(n), repeat=3)))
    w = np.zeros((len(sites), 2), complex)
    w[0] = [1., 1j]
    result = np.zeros_like(w)
    for d, step, rate in zip(pattern.directions, pattern.steps, pattern.rate, strict=True):
        # Apply the two shifts on the common horizontal address and the
        # distinct surface coordinates before indexing the joint register.
        left = (sites[:, [0, 1]]+d[[0, 1]]) % n
        right = (sites[:, [0, 2]]+d[[0, 2]]) % n
        np.testing.assert_array_equal(left[:, 0], right[:, 0])
        ix = (left[:, 0]*n+left[:, 1])*n+right[:, 1]
        effect = (np.eye(2)+np.einsum("i,ijk->jk", step, transport.AXES))/2
        result += rate*(w-w[ix]) @ effect.T
    transformed = np.fft.fftn(result.reshape(n, n, n, 2), axes=(0, 1, 2)).reshape(-1, 2)
    zeros = []
    for ix, momentum in enumerate(sites):
        k = np.linalg.solve(repeat.BASIS, 2*np.pi*momentum/n)
        q = continuum.matrix(pattern, k)
        close(q @ w[0], transformed[ix])
        values = np.linalg.svd(q, compute_uv=False)
        close(*values)
        if values[1] < 1e-10:
            zeros.append(ix)
    assert zeros == [0]


def test_refinement_reader_and_fixed_control(data):
    pattern, _ = repeat.recover(data, True)
    initial = continuum.calibration()
    m = 3*initial["fit"]["chi"]
    speed = pattern.moment/2
    close(continuum.contact(initial["fit"]["exchange"], 1.5*m), initial["rates"][0][:2])
    fixed = continuum.bank(pattern, 1, False)
    for n in (1, 2, 8):
        changed = continuum.bank(pattern, n, True)
        close(continuum.costs(fixed, 0.)["add"]*n, n*m)
        close(continuum.costs(changed, 0.)["add"]*n, m)
        for k in np.random.default_rng(n).normal(size=(8, 3))/5:
            q = continuum.matrix(pattern, k/n)
            s = np.linalg.svd(q, compute_uv=False)[0]
            paid = continuum.costs(changed, s, n*continuum.STOP)
            target = np.hypot(m, speed*np.linalg.norm(k))
            bound = continuum.price_bound(m, speed, np.linalg.norm(k), n)
            assert abs(n*paid["add"]-target) < bound+1e-12
            # An independent four-mode matrix on both polarizations.
            h = np.block([[-m*np.eye(2), n*q.conj().T], [n*q, m*np.eye(2)]])
            _, frame = np.linalg.eigh(h)
            positive = frame[:, 2:]
            response = expm(-1j*continuum.STOP*h) @ positive @ positive.conj().T
            close(response[2:, 2:], np.eye(2)*paid["returned"])
            close(paid["weight"], (1+m/(n*paid["add"]))/2)


def test_reflections_in_ordered_depth(data):
    pattern, _ = repeat.recover(data, False)
    unit, taps = slab.taps(pattern)
    np.testing.assert_array_equal([taps[x] for x in (-2, -1, 1, 2)],
                                  [[0, 1], [2, 6], [6, 2], [1, 0]])
    for layers in (3, 4, 17, 40):
        q = slab.normal(pattern, layers)
        idle = np.zeros_like(q)
        full = slab.tilted(pattern, layers, np.zeros(2))
        close(full, np.block([[q, idle], [idle, q.T]]))
        one = np.eye(len(q))-np.eye(len(q))[slab.shift(layers, 1)]
        two = np.eye(len(q))-np.eye(len(q))[slab.shift(layers, 2)]
        assert np.linalg.eigvalsh(5*one.T @ one-two.T @ two).min() > -1e-12
        bound = unit*(4-np.sqrt(5))*one
        for op in (q, q.T):
            assert np.linalg.eigvalsh(op.T @ op-bound.T @ bound).min() > -1e-12
        pitch = np.array([.01, -.02])
        tilted = slab.tilted(pattern, layers, pitch)
        assert np.linalg.norm(tilted-full, 2) <= np.linalg.norm(pitch)*sum(pattern.rate)
        assert np.linalg.eigvalsh(tilted+tilted.conj().T)[0] > 1e-6


def test_slab_reading_without_normal_reduction(data):
    pattern, _ = repeat.recover(data, True)
    mass = 3*continuum.calibration()["fit"]["chi"]
    row = slab.compare(pattern, 1, mass)
    layers = row["layers"]
    q = slab.tilted(pattern, layers, np.zeros(2))
    eye = np.eye(len(q))
    h = np.block([[-mass*eye, q.conj().T], [q, mass*eye]])
    energy, frame = np.linalg.eigh(h)
    x = np.zeros(len(h), complex)
    x[len(q):len(q)+2*layers] = np.exp(1j*row["pitch"]*np.arange(2*layers)/2)/np.sqrt(2*layers)
    weights = abs(x.conj() @ frame)**2
    z = (weights*(energy > 0)) @ np.exp(-1j*continuum.STOP*energy)
    close(row["amplitude"], [z.real, z.imag])
    assert 0 < row["rms"] < row["bound"] and row["modes"] == 3


def test_marginal_launch_reduction(data):
    ports = transport.build(data, False)
    i, = np.flatnonzero(ports.reports == 5854)
    part, _ = chart.restrict(ports, i, chart.actions(ports))
    out = coincidence.launch(part, part.reports[:4])
    close(out.sum(axis=1), 1.)
    assert np.linalg.norm(out[0]-out[1]) > .01
