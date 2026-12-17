"""Predict both stopped responses with independent charge projectors."""

import json

import numpy as np

from . import field_cross as c
from .test_field_positions import exact
from .test_motion import same, saved


def test_records():
    r = c.make()
    same(json.loads(json.dumps(r)), saved("field_cross"))
    assert r["rank_three"] == ["CABE"]
    assert min(t["indirect_lower"] for t in r["tags"].values()) > 0.00426


def test_actual_tag_marked_and_unmarked():
    U, z, w = exact()
    for tag in (4, 5):
        C, A, B = [w[:, i] == tag for i in (2, 0, 1)]
        q = U @ (z * C)
        first = U @ (A * q)
        omitted = U @ (U @ q)
        rest = U @ (U @ (~A * q))
        for k in [3, 4]:
            end = w[:, k] == tag
            Y = (U @ first)[end]
            X = rest[end]
            np.testing.assert_allclose((U @ (first * B))[end], Y, atol=1e-12)
            np.testing.assert_allclose(Y + X, omitted[end], atol=1e-12)
            norm = lambda x: float(np.vdot(x, x).real)
            if k == 4:
                r = saved("field_cross")["tags"][str(tag)]
                assert abs(norm(X + Y) - r["C_E"]) < 0.000401
                assert abs(norm(X) + norm(Y) - r["C_unread_A_E"]) < 0.000401
                assert r["indirect_lower"] < norm(Y)
                assert abs(norm(Y) - r["C_A_B_E"]) < 0.000401
            else:
                assert (
                    abs(norm(Y) - saved("field_joint")["CABD"][str(tag)]["rate"])
                    < 0.000352
                )
