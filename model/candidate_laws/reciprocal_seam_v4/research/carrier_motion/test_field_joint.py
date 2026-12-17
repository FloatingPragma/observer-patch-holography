"""Compare the independent affine charts and nonlinear reading."""

import json

import numpy as np

from . import field_joint as j
from .test_motion import same, saved


def test_replay():
    r = j.make()
    same(json.loads(json.dumps(r)), saved("field_joint"))
    assert r["signed_census"]["single_write_resolving"] == [0, 4]
    for row in r["panels"].values():
        assert row["max_late_residual"] <= 0.5e-6
        assert row["tests"] == 20
    assert r["panels"]["P"]["late_rank"] == 4
    assert r["panels"]["Q"]["late_rank"] == 3


def test_different_tetrahedra():
    a, b = [
        np.array(saved(k)["panels"]["P"][field])
        for k, field in (
            ("field_positions", "squared_distances"),
            ("field_joint", "squared_ranges"),
        )
    ]

    def det(D, index):
        i = ["ABCDE".index(n) for n in index]
        r = np.ones((5, 5))
        r[0, 0] = 0
        r[1:, 1:] = D[np.ix_(i, i)]
        return np.linalg.det(r) / 8

    # Field chart has B,C,D collinear. The mixed chart has A,C,E collinear.
    np.testing.assert_allclose(
        [det(x, i) for x in (a, b) for i in ("CABE", "CABD")],
        [2.5, 0, 0, 4 / 405],
        atol=1e-12,
    )
    assert abs(a[0, 1] / a[0, 2] - b[0, 1] / b[0, 2]) > 0.02
