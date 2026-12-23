"""Audit the detector against an independent matrix calculation and the reference law."""

import json
from itertools import product
from math import sqrt

import numpy as np
from flint import ctx

from ..return_vote import law, run
from ..return_vote.frames import opposite, ports
from . import hardware, panel, read


def projectors():
    directions = np.array(law.vertices, dtype=float)
    directions[abs(directions) == 2] *= (1 + sqrt(5)) / 4
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    return (np.eye(2) + np.einsum("ai,ijk->ajk", directions, pauli)) / 2


def test_trace_probabilities_for_every_input_and_axis():
    p = projectors()
    sym = (np.eye(4) + np.eye(4)[[0, 2, 1, 3]]) / 2
    inputs = list(product(ports, repeat=2))
    live = np.array([sym @ np.kron(p[i], p[j]) @ sym for i, j in inputs])
    live /= np.trace(live, axis1=1, axis2=2)[:, None, None]
    for axis in ports:
        plus = np.kron(p[axis], p[axis])
        minus = np.kron(p[opposite[axis]], p[opposite[axis]])
        atoms = np.array([plus, minus, sym - plus - minus])
        np.testing.assert_allclose(atoms @ atoms, atoms, atol=1e-14)
        direct = np.array([read.forecast(i, j, axis) for i, j in inputs])
        expected = np.einsum("ijk,lkj->il", live, atoms)
        np.testing.assert_allclose(expected, direct, atol=1e-14, rtol=0)
        np.testing.assert_array_equal(read.forecast(axis, axis, axis), [1, 0, 0])
        np.testing.assert_array_equal(
            read.forecast(axis, opposite[axis], axis), [0, 0, 1]
        )


def test_half_turn_action():
    with ctx.workprec(128):
        basis = law.unit_axes()
        for u, v in product(basis, repeat=2):
            w = hardware.turn(u, v)
            assert 0 in law.dot(w, w) - law.dot(u, u)
            assert all(0 in x - y for x, y in zip(hardware.turn(w, v), u, strict=True))
    assert read.forecast(1, 1, rotate=False)[-1] == 0
    assert read.forecast(1, 1)[-1] > 0


def test_live_preparation_and_addresses():
    mesh, desk = law.issue(next(run.screens()))
    plans = hardware.layout(desk)
    assert plans[6] == (3, (6, 9), (6, 10), (6, 4))
    words = run.calibration()
    for arm in panel.ARMS:
        book = panel.settled(mesh, desk, 23124000, arm)
        rows = read.recover(json.loads(json.dumps(run.archive(book))), plans, words)
        if arm == "ordinary":
            ordinary = rows
        for corner, (first, second, answer) in rows.items():
            assert ordinary[corner][:2] == (first, second)
            if arm != "ordinary":
                assert answer in {(1, 1), (0, 1), (0, -1)}
