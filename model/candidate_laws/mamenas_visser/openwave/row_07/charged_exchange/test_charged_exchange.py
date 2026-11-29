"""Literal six-level transports, calibrated occupied-sector representation and monitor controls."""

from itertools import product
import math

import numpy as np

from . import measure as study
from . import route


def turn_tensor(psi, u, axis):
    return np.moveaxis(np.tensordot(u, psi, axes=(1, axis)), 0, axis)


def move(psi, i, j, sg, labels, word):
    # Direct six-level Kraus action, including first committed sign and both endpoint sectors.
    branch = (psi + (1 if sg == 0 else -1) * psi.swapaxes(i, j)) / 2
    ops = study.law.seam_kraus(tuple(sorted((labels[i], labels[j]))), math.sqrt(2 * sg))
    return turn_tensor(turn_tensor(branch, ops[word[0]], i), ops[word[1]], j)


def test_native_two_ejections_and_entire_three_hop_route():
    labels = (*study.face(4), 7)
    rng = np.random.default_rng(11609)
    v = rng.normal(size=27) + 1j * rng.normal(size=27)
    v /= np.linalg.norm(v)
    h = [1, 0, 0, 0, 0, 0]
    full = np.zeros([6] * 6, dtype=complex)
    full[3:, 3:, 3:, :, :, :] = np.kron(v, np.kron(h, np.kron(h, h))).reshape(
        3, 3, 3, 6, 6, 6
    )
    incoming = move(move(full, 1, 3, 0, labels, (0, 1)), 2, 4, 0, labels, (0, 1))
    assert np.isclose(np.vdot(incoming, incoming), 1 / 16)
    ejecta = np.outer(v, v.conj()).reshape(3, 9, 3, 9).trace(axis1=0, axis2=2)
    for block, sites in ((1, (3, 4, 5)), (0, (1, 2, 0))):
        logical = (
            ejecta if block else np.diag([1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        )
        for direction in ("forward", "reverse"):
            left, r, c = (
                sites if direction == "forward" else (sites[1], sites[0], sites[2])
            )
            for signs in product((0, 1), repeat=3):
                actual = incoming
                for sg, (a, b) in zip(signs, ((left, c), (r, left), (c, r))):
                    actual = move(actual, a, b, sg, labels, (1 - block, block))
                prob = np.vdot(actual, actual).real
                assert np.isclose(prob, 1 / 1024)
                parity = (
                    np.vdot(actual, actual.swapaxes(sites[0], sites[1])).real / prob
                )
                x, y = route.rotations(
                    tuple(labels[j] for j in sites), direction, signs, block
                )
                u = np.kron(x, y)
                truth = np.trace(u @ logical @ u.T @ route.F).real
                assert abs(parity - truth) < 3e-12


def test_true_exchange_of_qutrit_reference_registers():
    labels = (0, 1, 5)
    for block in (0, 1):
        initial = np.zeros((6, 6, 6, 3, 3), dtype=complex)
        for i, j in product(range(3), repeat=2):
            initial[3 * block + i, 3 * block + j, 3 * (1 - block), i, j] = 1 / 3
        for direction in ("forward", "reverse"):
            left, r = (0, 1) if direction == "forward" else (1, 0)
            for signs in product((0, 1), repeat=3):
                actual = initial
                buffer = np.eye(3)[0]
                for sg, (a, b) in zip(signs, ((left, 2), (r, left), (2, r))):
                    actual = move(actual, a, b, sg, labels, (1 - block, block))
                    full = sum(
                        study.law.seam_kraus(
                            tuple(sorted((labels[a], labels[b]))), math.sqrt(2 * sg)
                        )
                    )
                    s = slice(3 * (1 - block), 3 * (1 - block) + 3)
                    buffer = full[s, s] @ buffer
                x, y = route.rotations(labels, direction, signs, block)
                s = slice(3 * block, 3 * block + 3)
                t = slice(3 * (1 - block), 3 * (1 - block) + 3)
                tmp = turn_tensor(turn_tensor(actual[s, s, t], y.T, 0), x.T, 1)
                delivered = np.tensordot(tmp, buffer.conj(), axes=(2, 0)).ravel()
                delivered /= np.linalg.norm(delivered)
                home = initial[s, s, 3 * (1 - block)].ravel()
                crossed = initial.swapaxes(0, 1)[s, s, 3 * (1 - block)].ravel()
                assert np.isclose(abs(np.vdot(home, delivered)) ** 2, 1 / 9)
                assert np.isclose(abs(np.vdot(crossed, delivered)) ** 2, 1)


def test_mub_witness_spin_and_det_release():
    witness = np.zeros((27, 27), dtype=complex)
    for b in study.BASIS:
        scores = [
            int(a == b0) + int(a == c) + int(b0 == c)
            for a, b0, c in product(range(3), repeat=3)
        ]
        witness += (b * np.array(scores)) @ b.conj().T
    np.testing.assert_allclose(
        witness, 3 * study.T + sum(study.F.values()), atol=5e-14, rtol=0
    )
    eig = np.linalg.eigvalsh(witness)
    assert np.allclose(eig, sorted([0] + [3] * 16 + [6] * 10))
    q = np.diag([1, 1, 1])
    spin = [1j * study.law.hat(axis) for axis in np.eye(3)]
    js = [np.kron(j, q) + np.kron(q, j) for j in spin]
    jj = sum(j @ j for j in js)
    p = (np.eye(9) - route.F) / 2
    np.testing.assert_allclose(jj @ p, 2 * p, atol=2e-13)
    eig = np.linalg.eigvalsh(jj)
    assert np.allclose(eig, sorted([0] + [2] * 3 + [6] * 5))
    pure = np.outer(study.DET, study.DET)
    face = study.face(4)
    measured = study.release(pure, face, "free")
    density = sum(w * v for w, v in measured if v is not None)
    tr = np.trace(study.turn(*face[:2]))
    expected = 1 / 9 + 8 / 9 * (tr / 3) ** 2
    assert np.isclose(np.trace(density @ pure), expected)
    marked = (1 - np.trace(study.F[(1, 2)] @ density)) / 2
    assert np.isclose(marked, 1 / 9 + 8 / 9 * (3 + tr**2) / 12)


def test_stored_path_records_and_basis_independent_admission():
    # Both pointer words are kept in the registered path/park visibility.
    move_flag, stay_flag = np.eye(4)[[1, 2]]
    for phase in (1.0, 1j, -1.0, np.exp(0.2j)):
        assert abs(np.vdot(stay_flag, phase * move_flag)) == 0
        assert np.isclose(np.vdot(move_flag, phase * move_flag), phase)
    rng = np.random.default_rng(4967)
    v = rng.normal(size=(3, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    s, r = study.preparation(v)
    admission = math.prod(sum(a[1::2]) for a in s)
    d = abs(np.linalg.det(v)) ** 2 / 6
    a = (1 - (v[0] @ v[1]) ** 2) / 2
    assert np.isclose(admission, d + (a - d) * 4**-15, rtol=1e-11)
    assert np.isclose(study.DET @ r @ study.DET, d / admission)
