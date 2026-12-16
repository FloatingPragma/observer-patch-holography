"""Colour tests and the separation between local and coherent pair readings."""

import json
import math

import numpy as np
import pytest
from scipy.linalg import expm

from . import matched_pair as p

DATA = json.loads(p.OUT.read_text())
ID = np.eye(2)
X = ID[::-1]
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
SWAP = np.eye(4)[[0, 2, 1, 3]]
U = expm(-1j * p.RATE * (np.eye(4) - SWAP))


@pytest.mark.parametrize("bias", [0, 1])
def test_all_terminal_words_and_competing_positions(bias):
    data = DATA["source"]
    s = p.guide(data, bias, False)
    assert len(s.words) == 2520
    assert [
        [tuple(p.HOMES.index(x) for x in s.edges[i]) for i in layer]
        for layer in s.layers
    ] == [
        [(8, 9), (1, 4), (2, 6)],
        [(3, 8), (0, 1), (2, 7)],
        [(1, 5), (0, 2)],
        [(0, 3)],
    ]
    assert s.fluxes[0] == (0, 0, 0, bias, 0, 0, 3, 0, 0)
    got = p.replay(data, bias)
    assert got == pytest.approx(DATA["replay"][bias], abs=2.0e-12, rel=0)
    hop = (
        abs(
            expm(-1j * np.array([[p.RATE, -p.RATE], [-p.RATE, p.RATE + 16 / 108]]))[
                1, 0
            ]
        )
        ** 2
    )
    assert got["collision"] == pytest.approx(hop, abs=1.0e-12, rel=0)
    assert 0.24910 < got["at_7450_and_7448"] < 0.24911
    # Third sweep. A joint order decoder after a sharp report now has positive error.
    assert 0.0042 < got["later_error_floor"] < 0.0043
    assert got["later_joint_error"] >= got["later_error_floor"]
    assert got["later_same"] == pytest.approx(0.6538861439529179, abs=1e-12, rel=0)
    assert got["later_opposite"] == pytest.approx(0.7188015921267534, abs=1e-12, rel=0)


def test_local_logical_axes_and_unread_mark():
    basis = np.eye(4)[:, [1, 2]]
    for V, obs in ((basis, -np.kron(ID, Z)), (U @ basis, -np.kron(X, Y))):
        np.testing.assert_allclose(V.conj().T @ obs @ V, Z, atol=1e-14)
        np.testing.assert_allclose(V.conj().T @ np.kron(X, X) @ V, X, atol=1e-14)
    for v in (U @ basis).T:
        rho = np.outer(v, v.conj())
        unread = np.diag(np.diag(rho))
        assert abs(np.trace(np.kron(X, Y) @ unread)) < 1e-14
        for axis in (0, 1):
            reduced = np.trace(rho.reshape(2, 2, 2, 2), axis1=axis, axis2=axis + 2)
            np.testing.assert_allclose(reduced, ID / 2, atol=1e-14)


def test_mixed_competitor_bounds_and_attainment():
    delta = U @ np.kron(Z, ID / 2) @ U.conj().T
    pt = delta.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    effect = sum(
        np.kron((ID + x * X) / 2, (ID + (Z - x * Y) / math.sqrt(2)) / 2)
        for x in [-1, 1]
    )
    limit = sum(np.maximum(np.linalg.eigvalsh(pt), 0))
    assert limit == pytest.approx(1 / math.sqrt(2), abs=1e-14)
    assert np.trace(effect @ delta) == pytest.approx(limit, abs=1e-14)
    assert np.trace(
        (U @ np.kron((ID + Z) / 2, ID) @ U.conj().T) @ delta
    ) == pytest.approx(1, abs=1e-14)
    assert sum(np.maximum(delta.diagonal().real, 0)) == pytest.approx(0.5)
    p0 = DATA["replay"][0]["collision"]
    assert DATA["error"] == pytest.approx(
        dict(
            order=0,
            unread_order=p0 / 2,
            mixed_sharp=p0 / 6,
            mixed_local=p0 * (1 - limit) / 3,
            mixed_joint=0,
        ),
        abs=1.0e-12,
        rel=0,
    )
