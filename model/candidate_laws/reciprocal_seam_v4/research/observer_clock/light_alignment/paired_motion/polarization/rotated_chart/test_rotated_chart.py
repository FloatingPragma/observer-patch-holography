"""Check geometry by direct positions and the order signal by dense occupied columns."""

import numpy as np
import pytest
from scipy.linalg import expm

from ... import survey
from .. import supply, transport
from ..electric_turn import pulse
from ..fixed_fork import fork
from . import chart, turn


@pytest.fixture(scope="module")
def ports():
    return transport.build(survey.recover(), True)


def test_all_centres_and_selected_intersection(ports):
    sample, images, receipt = chart.census(ports)
    assert receipt["stars"] == 933 and receipt["centre"] == 5854
    assert receipt["min_distance"] > 1.76
    assert receipt["centres_at_peak"] == 1
    assert receipt["selected"]["bookings"] == 299 and receipt["selected"]["links"] == 776
    # Independent construction. Intersect the coordinate images first,
    # then all transported edges. Traverse only the original positions.
    origin, = np.flatnonzero(ports.reports == receipt["centre"])
    scale = np.array([np.sqrt(3), 1, 1])/2
    pos = np.rint((ports.positions-ports.positions[origin])/scale).astype(int)
    names = {tuple(p): i for i, p in enumerate(pos)}
    n = len(names)
    adjacent = [set(row[row < n]) for row in ports.targets[:n]]
    maps = np.array([[names.get(tuple(p), -1) for p in pos @ r.T] for r in chart.GROUP])
    valid = np.all(maps >= 0, axis=0)
    found, pending, edges = {origin}, [origin], set()
    while pending:
        i = pending.pop()
        for j in adjacent[i]:
            if valid[j] and all(row[j] in adjacent[row[i]] for row in maps):
                edges.add(tuple(sorted((i, j))))
                if j not in found:
                    found.add(j)
                    pending.append(j)
    indices = np.array(sorted(found))
    np.testing.assert_array_equal(ports.reports[indices], sample.reports)
    np.testing.assert_array_equal(indices[images], maps[:, indices])
    assert len(edges) == 776


def test_local_kernel_dimension(ports):
    eye = np.eye(2)
    for r in chart.GROUP:
        constraints = []
        for d in ports.directions:
            a = np.einsum("i,ijk->jk", d, transport.AXES)
            b = np.einsum("i,ijk->jk", r @ d, transport.AXES)
            constraints.append(np.kron(a.T, eye)-np.kron(eye, b))
        # One complex factor is free. Trivial tag action fails off identity.
        system = np.vstack(constraints)
        assert np.linalg.matrix_rank(system, tol=1e-10) == 3
        assert (np.linalg.norm(system @ eye.ravel()) < 1e-12) == np.array_equal(r, np.eye(3))


def test_order_on_dense_occupied_inputs(ports):
    centres, = np.where((ports.targets[:len(ports.reports)] < len(ports.reports)).all(axis=1))
    perm = chart.actions(ports)
    centre = next(i for i in centres if len(chart.component(ports, int(i), perm)[0]) == 17)
    sub, images = chart.restrict(ports, centre, perm)
    h = transport.hamiltonian(sub.operator(), supply.price(fork.partition()))
    unit = expm(-1j*h.toarray())
    axes, quarter, _, _ = turn.transfers(sub, h, np.random.default_rng(864))
    exchange = turn.exchange(axes, np.random.default_rng(26))
    np.testing.assert_array_equal(exchange.sum(axis=2), np.full((2, 4), 2**38))
    assert max(exchange[:, 0, 0]) < 100 and min(exchange[:, 2, 0]) > .12*2**38
    x, y = [turn.act(images[k], a).toarray() for k, a in zip((2, 4), axes, strict=True)]
    np.testing.assert_allclose(x @ unit, unit @ x, atol=1e-13)
    np.testing.assert_allclose(y @ unit, unit @ y, atol=1e-13)
    reverse = turn.act(images[1], quarter[1]).toarray()
    assert np.linalg.norm(reverse @ unit-unit @ reverse) > .01
    # Compare determinants on explicit filled Slater columns. Remove the
    # actual resting A column and add the actual resting B column.
    values, basis = np.linalg.eigh(h.toarray())
    occupied = basis[:, values < 0]
    source = pulse.ends(sub)[0][:, 0]
    half = len(source)//2
    remove = np.roll(source, half)
    weight = remove.conj() @ occupied
    _, _, vh = np.linalg.svd(weight[None, :], full_matrices=True)
    depleted = occupied @ vh[1:].conj().T
    added = np.column_stack((occupied, source))
    rates = []
    for frame in (depleted, occupied, added):
        left = x @ y @ frame
        right = y @ x @ frame
        rates.append((1-np.linalg.det(left.conj().T @ right).real)/2)
    np.testing.assert_allclose(rates, turn.overlap(axes, len(sub.reports)), atol=1e-12)
    np.testing.assert_allclose(rates, [1., 0., 1.], atol=1e-12)
    np.testing.assert_allclose(turn.overlap([np.eye(2)]*2, 17), 0.)


def test_wrong_strength_and_broken_boundary(ports):
    import copy
    wrong = copy.deepcopy(ports)
    wrong.weights[0] *= .97
    with pytest.raises(ValueError, match="price"):
        chart.actions(wrong)
    sub, images = chart.restrict(ports, int(np.flatnonzero(ports.reports == 5854)[0]),
                                 chart.actions(ports))
    h = transport.hamiltonian(sub.operator(), supply.price(fork.partition()))
    u = turn.act(images[2], transport.AXES[0])
    assert turn.error(h, u) < 1e-12
    # A local energy change away from the turn axis spoils covariance.
    i, = np.flatnonzero(sub.reports == 801)
    assert images[2, i] != i
    h[i, i] += 1/108
    assert turn.error(h, u) > .009
