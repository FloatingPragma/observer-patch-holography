"""Tests of the carrier, local gauge law and operator reduction."""

from collections import Counter

import numpy as np
import pytest

from model.executable_model.symmetry import rotations

from ..reciprocal_seam_v5.base.cell import port_service
from ..reciprocal_seam_v5.base.journal import observer_journal
from ..reciprocal_seam_v5.spheres import preparation
from .cell import corner, weights
from .sector import Law, Pair


def test_native_port_cost_and_algebra():
    generators = 1j * np.asarray(port_service())
    assert weights() == {"colour": (4, 2, 6), "weak": (6, -3, 4)}
    # Test closure over the reals, independence, and the invariant inner product.
    def flatten(items):
        rows = items.reshape(-1, 25)
        return np.hstack((rows.real, rows.imag))

    settings = flatten(generators)
    products = generators[:, None] @ generators[None, :]
    brackets = flatten(products - products.swapaxes(0, 1))
    assert np.linalg.matrix_rank(np.vstack((settings, brackets)), tol=1e-10) == 12
    metric = settings @ settings.T
    for permutation in rotations():
        assert np.allclose(metric[np.ix_(permutation, permutation)], metric)


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_carrier_and_obstruction_to_equal_signs(level):
    board = preparation(level)
    graph, reverse = board["neighbors"], board["reverse"]
    assert graph.shape == (20 * 4**level, 3)
    assert np.all(graph[graph, reverse] == np.arange(len(graph))[:, None])
    assert np.all(reverse[graph, reverse] == np.arange(3))
    assert Counter(len(corner(level, s)) for s in range(3)) == {5: 1, 6: 2}
    # For equal hopping signs a clock profile has to alternate on every
    # edge. On an odd ring f[0] = -f[0]. Connectivity forces f = 0.
    marked, work = {0}, [0]
    while work:
        for peer in graph[work.pop()]:
            if peer not in marked:
                marked.add(peer)
                work.append(peer)
    assert len(marked) == len(graph)


def test_registered_journal_can_carry_the_endpoint_alphabet():
    graph = preparation(1)["neighbors"]
    ports = [list(enumerate(neighbours)) for neighbours in graph]
    owners = corner(1, 0)
    for a in owners:
        for b in owners:
            readings = [1] * len(graph)
            readings[a] += 1
            readings[b] -= 1
            for receiver in (0, 16):
                journal = observer_journal(ports, readings, receiver)
                recovered = {receiver: journal["initial_load"]}
                for version in journal["versions"]:
                    for delivery in version["deliveries"]:
                        recovered.update(delivery["readings"])
                assert [recovered[x] for x in range(len(graph))] == readings


@pytest.mark.parametrize("block", ["weak", "colour"])
@pytest.mark.parametrize("branch", ["centre", "repair"])
@pytest.mark.parametrize("n,closed", [(2, False), (5, True), (6, True)])
def test_every_electric_basis_transition(block, branch, n, closed):
    pair = Pair(Law(branch=branch, loop=0.37), block, n, closed=closed)
    h = pair.h
    assert (h - h.T).nnz == 0
    e = pair.flux if closed else np.pad(pair.flux, ((0, 0), (0, 1)))
    demand = pair.q * (np.eye(n, dtype=int)[pair.a] - np.eye(n, dtype=int)[pair.b])
    assert np.all((e - np.roll(e, 1, axis=1) - demand) % 13 == 0)

    row, col = h.nonzero()
    delta = (e[row] - e[col] + 6) % 13 - 6
    changed = (pair.a[row] != pair.a[col]) | (pair.b[row] != pair.b[col])
    assert np.all(np.count_nonzero(delta[changed], axis=1) == 1)
    assert np.all(np.max(abs(delta[changed]), axis=1) == abs(pair.q))
    loop = (row != col) & ~changed
    assert np.all(abs(delta[loop]) == 1)
    assert np.all(delta[loop] == delta[loop, :1])
    assert np.sum(loop) == (2 * pair.size if closed else 0)


@pytest.mark.parametrize("n", [5, 6])
def test_uniform_pair_with_a_moving_field_and_wrong_transport(n):
    for same in (True, False):
        pair = Pair(Law(), "weak", n, closed=True, same_sign=same)
        uniform = sum(pair.ket(x, x, 1) for x in range(n)) / np.sqrt(n)
        p = pair.endpoints(pair.release(uniform, 0.37))
        if same:
            assert np.trace(p) < 0.9
        else:
            assert np.max(abs(p - np.eye(n) / n)) < 1e-12


def test_gauss_order_has_room_for_both_charge_signs():
    for order in (0, 5, 6, 8, 7.5):
        with pytest.raises(ValueError):
            Law(modulus=order)


def test_pentagon_from_all_electric_configurations():
    # Independent construction. Enumerate every field, filter on divergence,
    # and infer allowed neighbours by comparing pairs of basis states.
    n, m = 5, 13
    fields = np.indices((m,) * n, dtype=np.int16).reshape(n, -1).T - 6
    div = (fields - np.roll(fields, 1, axis=1)) % m
    eye = np.eye(n, dtype=int)
    states = []
    for x, y in np.ndindex(n, n):
        desired = (-3 * (eye[x] - eye[y])) % m
        allowed = fields[np.all(div == desired, axis=1)]
        assert len(allowed) == m
        states.extend((x, y, *field) for field in allowed)
    states = np.array(states)
    a, b = states[:, :2].T
    field = states[:, 2:]
    shift = (field[:, None] - field[None, :]) % m
    moved = np.count_nonzero(shift, axis=2)
    da = a[:, None] != a[None, :]
    db = b[:, None] != b[None, :]
    energy = (field**2).sum(axis=1) / 2 + (a != b) + 1
    h = np.diag(energy)
    h[da & ~db & (moved == 1)] = -1
    h[db & ~da & (moved == 1)] = 1
    loop = (shift == 1).all(axis=2) | (shift == m - 1).all(axis=2)
    h[~da & ~db & loop] = -0.5
    assert np.all(np.count_nonzero(h, axis=1) == 7)
    energies, basis = np.linalg.eigh(h)
    initial = np.all(states == 0, axis=1)
    amplitudes = basis @ (np.exp(-0.67j * energies) * (basis.T @ initial))
    expected = np.zeros((n, n))
    np.add.at(expected, (a, b), abs(amplitudes) ** 2)
    pair = Pair(Law(), "weak", 5, closed=True)
    actual = pair.endpoints(pair.release(pair.ket(0, 0), 0.67))
    assert np.max(abs(actual - expected)) < 1e-12
