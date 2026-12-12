"""Check the terminal signs and inspect the comparison operators."""

import json
from math import sqrt, log
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_04.two_returns import (
    measure as m,
)


def data():
    return json.loads(m.FILE.read_bytes())


def test_read_again():
    d = data()
    assert d == m.run()
    u = d["unit"]
    assert d["half"] == 20857 and d["full"] == 41713
    err = sqrt(2 * log(21600) / d["trials"])
    assert abs(err - d["allowance"] / u) < 1e-10
    counts = np.array(d["counts"])
    assert counts.shape == (2, 2, 27)
    bell = counts.sum(axis=1).min() / d["trials"] - 1 - err
    assert bell > d["bell_lower"] / u > 0.954
    for r in d["rows"]:
        assert max(r["checks"]) == min(r["checks"]) == u
        assert r["no_bill"] / u < 0.08 and r["late"] / u < 0.99
        if r["age"] == 20857:
            assert r["worst"] / u > 1.936 and max(r["local"]) / u < 0.0013
        if r["age"] == 41713:
            assert sum(r["vacuum"]) / u < 0.01
    assert np.min(d["min_schmidt"]) / u > 7.68e-5
    assert d["radiation_both"] / u > 0.9663 and d["address_both"] / u > 0.999989


def test_products():
    Z = np.diag([1.0, -1.0])
    Y = np.array([[0, -1j], [1j, 0]])
    A, B = np.kron(Y, Z), np.kron(Z, Y)
    for s in [1, -1]:
        G = (np.eye(4) + s * A) @ (np.eye(4) + s * B) / 4
        assert np.linalg.matrix_rank(G) == 1
        np.testing.assert_allclose(
            np.trace(G.reshape(2, 2, 2, 2), axis1=0, axis2=2), np.eye(2) / 2
        )
        assert np.min(np.linalg.eigvalsh(G - s * (A + B) / 2)) > -1e-14


def test_pointer_data():
    d = data()
    u = d["unit"]
    raw = np.array(d["joint_raw"]) / u
    z = raw[..., 0] + 1j * raw[..., 1]
    cross = np.einsum("skyu,u->sky", z, [1, -1, -1j, 1j])
    np.testing.assert_allclose(abs(cross), 0.5, rtol=0, atol=3e-10)
    # The ratio cancels both local displacement corrections.
    ratio = cross[:, :, 1] / cross[:, :, 0]
    price = float(m.Fraction(d["clock_price"]))
    expected = np.exp(-1j * np.array([1, -1]) * price * d["half"] / 6)
    np.testing.assert_allclose(
        ratio, np.tile(expected[:, None], (1, 2)), rtol=0, atol=7e-10
    )
    assert np.max(abs(ratio + 1)) < 0.00008
