"""Check the quadratic response on many free advances and the altered reader."""

import json
from fractions import Fraction as Q
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained import (
    read as e,
)


def test_replay():
    assert e.run() == json.loads((e.HERE / "readings.json").read_bytes())
    assert e.run()["receiver_squared_bound"] == str(Q(22075, 1948377888))
    assert Q(22075, 1948377888) < Q(3367, 10**6) ** 2


def test_stationary():
    pp = next(
        k for k in e.r.price.send.m.source_data()[1] if k["ids"][:2] == [77348, 77458]
    )
    C = np.array(
        [
            [int(a == k) - int(b == k) for k in range(len(pp["ids"]))]
            for a, b in zip(pp["left"], pp["right"], strict=True)
        ]
    )
    areas = np.array(pp["corners"]) / 6

    def edge_vector(u):
        return np.array(
            [
                float(u.get(tuple(sorted((t[0], t[3]))), 0))
                * (1 if t[0] < t[3] else -1)
                for t in pp["taps"]
            ]
        )

    g, d = map(edge_vector, e.gradients())
    np.testing.assert_allclose(C.T @ g, 0, atol=1e-14)
    np.testing.assert_allclose(C.T @ d, 0, atol=1e-14)
    E = np.column_stack(
        [
            edge_vector({(e.r.A, e.r.B): 3}),
            *[np.sign(n) * 3 * C[:, pp["ids"].index(f)] for f, n in e.FACE.items()],
        ]
    )
    price = np.array([0.5, -5 / 408, -29 / 408, -30 / 408])
    B = np.zeros((len(areas), 4))
    expected = g * d / 12
    assert np.count_nonzero(expected) == 16
    total = np.zeros(len(g))
    for i in range(81):
        high = ((E + g[:, None]) ** 2 - g[:, None] ** 2) @ price
        low = E**2 @ price
        np.testing.assert_allclose((high - low) / 36, expected, atol=2e-14, rtol=0)
        np.testing.assert_allclose(B @ price, 0, atol=2e-14)
        # Omit all parked circulations on a second bank.
        total += g * E[:, 0] / 36 - expected
        assert np.linalg.norm(total, 1) < 0.202
        if i == 0:
            assert np.linalg.norm(total, 1) > 0.01
        B -= (C.T @ E) / (3 * areas[:, None])
        E += C @ B / 3
