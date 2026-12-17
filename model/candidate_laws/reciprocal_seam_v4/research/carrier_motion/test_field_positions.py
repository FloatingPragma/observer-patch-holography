"""Checks independent of the launch decoder and of its field metric."""

import json

import numpy as np
import pytest

from . import field_positions as f
from . import strand_motion as m
from .test_motion import same, saved


def exact():
    sector, words, _, z = m.apparatus()
    # Use the independent Hermitian spectral resolution of each layer.
    U = np.eye(len(z))
    for layer in sector.layers:
        w, V = np.linalg.eigh(sector._generator(layer))
        U = (V * np.exp(-1j * w)) @ V.T.conj() @ U
    return U, z, words


def test_receipt():
    r = f.make()
    same(json.loads(json.dumps(r)), saved("field_positions"))
    u, z, w = exact()
    tag = np.array([[list(row).index(i) for i in (4, 5)] for row in w])
    for k in range(4):
        truth = np.array([(abs(z) ** 2)[(tag == t).all(1)].sum() for t in f.PAIRS])
        for row in r["panels"].values():
            np.testing.assert_allclose(
                truth, row["frequencies"][k], atol=r["eps"], rtol=0
            )
            assert min(row["singular_lower"]) > 0.00056
        z = u @ z


def test_ruler_and_bad_levels():
    p = saved("field_positions")["panels"]["P"]
    a = np.array([[1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1]])
    assert np.linalg.matrix_rank(a) == 3
    np.testing.assert_array_equal(
        a @ (np.eye(3) * 2 + 1) @ a.T, p["unit_response_twice"]
    )
    with pytest.raises(ValueError):
        f.invert([[1, 1]], np.array(p["two_codes"]), 10**6)
    with pytest.raises(ValueError):
        f.gram(np.zeros((4, 4)), 10**6)


def test_construct_couplings():
    # Pack A-only and E-only outside the common AE group first.
    for panel in saved("field_positions")["panels"].values():
        m = panel["planes"]
        a, e, b = [np.array(m[k]) for k in ("has_A", "has_E", "both")]
        q = b.max()
        u = a.max() - q
        v = 1 - q - u
        assert u >= 0 and v >= 0
        assert np.all(
            b + np.maximum(a - b - u, 0) + np.maximum(e - b - v, 0) <= q + 1e-12
        )
        left, right = [
            np.array(m[k]) for k in ("upper_A_or_lower_E", "upper_E_or_lower_A")
        ]
        assert max(left.max(), right.max()) < 0.5
        assert not np.any(
            ((f.PAIRS[:, 0] == 0) | (f.PAIRS[:, 1] == 4))
            & ((f.PAIRS[:, 0] == 4) | (f.PAIRS[:, 1] == 0))
        )
