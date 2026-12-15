"""Rational rate bounds and independent backwards propagation of final effects."""

from fractions import Fraction as F
import json

import numpy as np
import pytest

from . import return_limit as a

DATA = json.loads(a.OUT.read_bytes())
r = a.r


def test_certified_bounds():
    for field in DATA["fields"].values():
        for age, b, c in [("8", 233, 622), ("32", 238, 207)]:
            rates = field["horizons"][age]["first"]
            rows = []
            for sample in rates:
                t, z, p, q, h = map(lambda x: F(str(x)), sample)
                rows.append([t, 2 * (q - p), -2 * h, 2 * z - t])
            t = rows[0][0]
            delta = [
                [x - y for x, y in zip(row, rows[0], strict=True)] for row in rows[1:]
            ]
            assert t + F(c, 1000) > 1
            assert (t + F(c, 1000) - 1) ** 2 > sum(row[0] ** 2 for row in delta)

            # The first two spatial columns are scaled by sqrt(3).
            def entry(i, j):
                x, y = delta[i], delta[j]
                return (
                    int(i == j) * F(b, 1000) ** 2
                    - (x[1] * y[1] + x[2] * y[2]) / 3
                    - x[3] * y[3]
                )

            x, y, z = [entry(i, i) for i in range(3)]
            u, v, w = entry(0, 1), entry(1, 2), entry(0, 2)
            assert x > 0 and x * y > u * u
            assert x * y * z + 2 * u * v * w > x * v * v + y * w * w + z * u * u
        for col, goal, limit in [(0, 1, 44), (1, 0.5, 31), (2, field["price"], 20)]:
            data = field["horizons"]["256"]["six_by_pilot"]
            means = [F(str(row[col])) for row in data]
            margin = F(limit, 10**6) - abs(means[0] - F(str(goal)))
            assert margin > 0 and margin**2 > sum(
                (v - means[0]) ** 2 for v in means[1:]
            )


def backward(u, v, lower, effect, horizon):
    codes = lower[:, [0, 2, 3]]
    same = (codes[:, None, :] == codes[None, :, :]).all(axis=2)
    miss = same & codes.any(axis=1)[:, None]
    success = v @ effect @ v.T
    x = np.zeros_like(u)
    for _ in range(horizon):
        x = u.conj().T @ (success + miss * x) @ u
    return v.T @ x @ v


@pytest.mark.parametrize("f", [0, -1])
def test_local_blocks_and_final_effects(f):
    key, _ = r.v.find(r.md.GROUP)
    field = DATA["fields"][str(f)]
    assert a.clean(a.panel(key, f)) == field
    u, lower, v, _ = a.rf.apparatus(key, f)
    eye = np.eye(3)
    p = (eye + 1j * eye[[1, 0, 2]]) / (1 + 1j)
    q = (eye + 1j * eye[[0, 2, 1]]) / (1 + 1j)
    for block, turn in zip(a.histories(u, lower, v), (p, p @ p, q @ p), strict=True):
        scalar = np.trace(turn.conj().T @ block) / 3
        np.testing.assert_allclose(block, scalar * turn, rtol=0, atol=1e-12)
    assert np.all(np.array(field["short"]) > [0.12, 0.007, 0.015])
    assert sum(field["short"]) < 0.15
    delayed = r.md.response(key, f)["delayed"]
    odd = np.outer(r.Q[:, 0], r.Q[:, 0])
    for i, effect in enumerate([eye, odd, delayed]):
        x = effect
        for _ in range(6):
            x = backward(u, v, lower, x, 256)
        rec = field["horizons"]["256"]
        expect = np.array(rec["six_by_pilot"])[:, i]
        got = [np.trace(x @ r.Q @ pilot @ r.Q.T).real for pilot in a.PILOTS]
        np.testing.assert_allclose(got, expect, atol=1e-9, rtol=0)
        if i:
            assert np.linalg.norm(x @ r.S) < 1e-10
    assert field["horizons"]["8"]["six_errors"][1] > 0.49
    m = a.channel(np.array(field["horizons"]["256"]["first"]))
    # The +Z versus -Z difference in unnormalized 02 odd rate is
    # twice the +Z versus equal difference.
    assert m[3, 0] + m[3, 3] > 0.159
