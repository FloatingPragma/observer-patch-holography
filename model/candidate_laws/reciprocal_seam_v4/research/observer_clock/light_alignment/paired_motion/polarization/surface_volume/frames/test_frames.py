"""Check reflection reciprocity, the frame reduction and the three-axis limit."""

import numpy as np
import pytest
from scipy.sparse import eye, kron

from .... import survey
from ....bulk import repeat
from ... import transport
from ...rotated_chart import chart
from .. import mirror, slab
from . import forecast, routing, spin, volume


def close(x, y, tol=1e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


@pytest.fixture(scope="module")
def sources():
    data = survey.recover()
    parent = transport.build(data, True)
    part, images = routing.centred(parent)
    return data, parent, part, images


def test_frames_and_moves(sources):
    data, parent, part, images = sources
    signed = transport.build(data, False)
    for ports, expected in ((parent, 182464), (part, 5984)):
        bank = routing.build(ports)
        table = bank.ports.targets
        n = len(ports.reports)
        starts, labels = np.nonzero(table//n == np.arange(len(table))[:, None]//n)
        ends = table[starts, labels]
        close(ports.positions[ends % n]-ports.positions[starts % n],
              ports.directions[labels]*bank.frames[starts//n])
        assert len(starts) == 16*ports.census()["links"]
        assert bank.census()["components"] == 1
        assert bank.census()["mirrored"] == expected
        for j in range(16):
            np.testing.assert_array_equal(np.argsort(table[:, j]), table[:, 15-j])
        original = routing.build(ports, 2)
        np.testing.assert_array_equal(original.ports.targets, ports.targets)
    np.testing.assert_array_equal(routing.build(signed).ports.targets, routing.build(parent).ports.targets)
    assert routing.turns(routing.build(part, 4), images) == [True, False]*4
    assert all(routing.turns(routing.build(part), images))


def test_character_reduction_on_arbitrary_columns(sources):
    bank = routing.build(sources[2])
    table, bits = forecast.characters(bank)
    words = []
    for mask in bits:
        matrix = np.eye(2)
        for flag, sigma in zip(mask, transport.AXES, strict=True):
            if flag:
                matrix = matrix @ sigma
        words.append(matrix)
    # Row frame and tag, column character and tag.
    basis = np.einsum("ab,bij->iajb", table/np.sqrt(8), words).reshape(16, 16)
    close(basis.conj().T @ basis, np.eye(16))
    transform = kron(basis, eye(len(bank.ports.reports)), format="csr")
    reduced = kron(eye(2), forecast.reduced(bank), format="csr")
    direct = bank.ports.operator()
    rng = np.random.default_rng(413)
    x = rng.normal(size=len(basis)*len(bank.ports.reports))
    for op, small in ((direct, reduced), (direct.conj().T, reduced.T)):
        close(op @ (transform @ x), transform @ (small @ x))


def test_hidden_frame_half_turn_control(sources):
    _, _, part, images = sources
    bank = routing.build(part)
    n = len(part.reports)
    h = transport.hamiltonian(bank.ports.operator(), (-1/36, 1/36))
    rivals = []
    for k in (2, 4):
        rotation = chart.GROUP[k]
        # If only the report address is checked, the frame can be changed
        # by left multiplication instead of conjugation. Both half turns
        # then commute and leave both tags untouched.
        index = {tuple(f): j for j, f in enumerate(bank.frames)}
        mapping = np.array([index[tuple(rotation @ f)] for f in bank.frames])
        image = (mapping[:, None]*n+images[k]).ravel()
        declared = bank.symmetry(rotation, images[k])
        np.testing.assert_array_equal(image % n, declared % n)
        assert np.all(image//n != declared//n)
        operator = spin.act(image, np.eye(2))
        assert np.max(abs(h @ operator-operator @ h)) < 1e-12
        rivals.append(operator)
    x, y = rivals
    assert (x @ y-y @ x).nnz == 0


def test_slab_all_frames(sources):
    data, ports, _, _ = sources
    pattern, _ = repeat.recover(data, False)
    dz = volume.steps(ports)[:, 2]
    frames = routing.signs(8)
    for layers in (4, 17):
        z = np.arange(layers)[:, None]+dz
        missing = (z < 0) | (z >= layers)
        _, use, flip = routing.rule(ports, missing, 8)
        np.testing.assert_array_equal(use, missing)
        assert np.all(frames[flip[missing]] == [1, 1, -1])
        for k in ([.25, 0.], [-.2, .5]):
            for sx, sy, _ in frames[::2]:
                p = np.array(k)*[sx, sy]
                close(mirror.folded(pattern, layers, p), slab.tilted(pattern, layers, p, counter=True))


def explicit_box(ports, length):
    origin = np.indices((length,)*3).reshape(3, -1).T+1
    sites = origin[origin.sum(axis=1) % 2 == 0]
    lookup = {tuple(p): j for j, p in enumerate(sites)}
    delta = volume.steps(ports)
    raw = np.array([[lookup.get(tuple(p+d), len(sites)+i) for d in delta]
                    for i, p in enumerate(sites)])
    array = transport.Ports(np.arange(len(sites)), sites*volume.UNITS,
                            ports.directions, ports.weights, raw)
    return routing.build(array), sites


def test_box_residual_by_direct_application(sources):
    _, parent, _, _ = sources
    for length in (8, 10):
        bank, sites = explicit_box(parent, length)
        assert bank.census()["components"] == 1
        k = np.pi/(length*volume.UNITS)
        phase = np.vstack([(sites-.5)*frame*np.pi/length for frame in bank.frames])
        direction, weights = parent.directions, parent.weights
        a, b = 0., 0.
        for signs in bank.frames:
            wave = np.exp(1j*(phase @ signs))*np.prod(signs)/(2j)**3
            arg = direction @ (k*signs)
            effects = (np.eye(2)+np.einsum("ia,abc->ibc", direction, transport.AXES))/2
            q = np.einsum("i,iab->ab", weights*(1-np.exp(1j*arg)), effects)
            s = np.linalg.norm(q[0])
            b = b+np.kron([1., 0.], wave)
            a = a+np.kron(q.conj().T[:, 0]/s, wave)
        close(np.linalg.norm(b)**2, length**3/2)
        a, b = a/np.linalg.norm(a), b/np.linalg.norm(b)
        matrix = bank.ports.operator()
        direct = [np.linalg.norm(matrix @ a-s*b), np.linalg.norm(matrix.conj().T @ b-s*a)]
        compact = volume.residuals(parent, length)
        close(compact["singular"], s)
        close(compact["residual"], direct)
    narrow = volume.bound(parent, 1, 1/36, 3*np.pi/64)
    fine = volume.bound(parent, 1024, 1/36, 3*np.pi/64)
    assert fine["rms_bound"] < .00004 < narrow["rms_bound"]
