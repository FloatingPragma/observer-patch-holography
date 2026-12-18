"""Check the Laplace comparison and the independent finite-support control."""

from itertools import permutations
import json
from pathlib import Path

import numpy as np
import pytest

from .. import spectral
from . import current, support


def test_distinct_blocks():
    a = np.arange(18, dtype=float).reshape(6, 3) / 3 - 2
    b = a[::-1] + 1
    pairs = list(permutations(range(len(a)), 2))
    np.testing.assert_allclose(
        spectral.quadratic(a, b), np.mean([a[i] * b[j] for i, j in pairs], axis=0)
    )
    mat = np.arange(9).reshape(3, 3)
    np.testing.assert_allclose(
        current.bilinear(a, mat), np.mean([a[i] @ mat @ a[j] for i, j in pairs])
    )
    direct = [a[list(p)].prod(axis=0) for p in permutations(range(len(a)), 4)]
    np.testing.assert_allclose(spectral.product4(a), np.mean(direct, axis=0))
    with pytest.raises(ValueError):
        spectral.product4(a[:3])


def test_mass_multiplier_from_laplace_derivatives():
    # Differentiate two independent finite Laplace sums by enumerating lines.
    e = np.array([0.11, 0.29, 0.62])
    c = np.array([[1, 4, 2], [3, 1, 2], [2, 3, 5]], dtype=float)
    c *= np.exp(-1.7 * e)

    def z(power):
        return (c @ e**power)[:, None]

    p2 = np.array([0.021])
    out = spectral.evaluate(z(0), z(1), z(2), np.ones((4, 1)), np.eye(1), p2)
    mass = (e[:, None] + e[None, :]) ** 2 - p2
    expected = np.mean([c[i] @ mass @ c[j] for i, j in permutations(range(3), 2)])
    np.testing.assert_allclose(out[1], 4 * expected)
    np.testing.assert_allclose(out[2], 128 * np.pi**2)


def test_orientation_changes_sign():
    tri = np.array([[0, 1, 2]])
    w = np.array([0.0, 0.0, 3.0])
    C = current.pairing(w, tri).toarray()
    assert C[0, 1] == 1
    np.testing.assert_array_equal(C.T, -C)
    np.testing.assert_array_equal(current.pairing(w, tri[:, ::-1]).toarray(), -C)


def test_graph_control_replays():
    saved = json.loads(Path(support.__file__).with_suffix(".json").read_text())
    rows = support.run()
    assert [r["homes"] for r in rows] == [20, 80, 320, 1280]
    for old, new in zip(saved, rows, strict=True):
        for key, value in old.items():
            if key == "active_sha256":
                assert new[key] == value
            else:
                np.testing.assert_allclose(new[key], value, atol=1e-12, rtol=1e-9)
        assert new["earliest_fourth"] > new["two_line"] > 0
        assert new["uniform_pred"] > 0 == new["uniform_fourth"]
        assert new["triplet_pred"] < 1e-20 < new["triplet_current"]
