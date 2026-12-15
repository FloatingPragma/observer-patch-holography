"""Independent six-colour checks by integer contraction in the full word basis."""

from itertools import permutations
import json

import numpy as np

from . import three_balance as t


def triple_projectors():
    eye = np.eye(27, dtype=np.int64)
    a = np.zeros((27, 27), dtype=np.int64)
    sym = a.copy()
    for p in permutations(range(3)):
        s = eye.reshape(3, 3, 3, 27).transpose(*p, 3).reshape(27, 27)
        sym += s
        a += s * (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
    return a, 6 * eye - a - sym


def words():
    inds = [sum((i - 1) * 3 ** (5 - j) for j, i in enumerate(w)) for w in t.pair.WORDS]
    for x, d in t.ensembles():
        w = np.zeros((x.cols, 729), dtype=np.int64)
        w[:, inds] = np.array(x.T, dtype=np.int64)
        assert (w * w).sum() == d
        yield w.reshape(-1, 27, 27)


def test_both_marginals_and_shifted_control():
    u, z, marked = words()
    a, o = triple_projectors()  # Six times each projector
    assert np.trace(a) == 6 and np.trace(o) == 96
    for v, w in ((u, z), (u.transpose(0, 2, 1), z.transpose(0, 2, 1))):
        assert np.array_equal(np.einsum("aij,akj->ik", v, v), 12 * a + 3 * o)
        assert np.array_equal(2 * w[0] @ w[0].T, o)
    assert np.array_equal(z[0], marked[0] - marked[1])
    assert np.array_equal(
        marked[1], marked[0].reshape((3,) * 6).transpose().reshape(27, 27)
    )
    for off in range(4):

        def hit(v):
            y = (
                v.reshape(-1, *([3] * 6))
                .transpose(0, *[1 + (off + i) % 6 for i in range(6)])
                .reshape(-1, 27, 27)
            )
            return int(np.einsum("aij,ik,akj", y, a, y))

        assert hit(u) + 18 * hit(z) == 6 * 72 * (1 if off in (0, 3) else 5)
        assert hit(u) + 12 * hit(marked) == 6 * 72 * 7 // 3


def test_terminals_and_known_generators():
    u, z, marked = words()

    def odd(v, i):
        return (
            v - v.reshape(-1, *([3] * 6)).swapaxes(i + 1, i + 2).reshape(v.shape)
        ) / 2

    def act(v, links):
        for i in links:
            v = v - (1 + 1j) * odd(v, i)
        return v

    for links, phase in (((1, 3), -1j), ((0, 2, 4), -1)):
        assert np.array_equal(act(z, links), phase * z)

    def expectation(v):
        norm = (v * v).sum()
        return np.array([np.vdot(odd(v, i), odd(v, i)).real / norm for i in range(5)])

    for denom in (17, 9):
        v = 5 * expectation(u) + (denom - 5) * expectation(z)
        np.testing.assert_array_equal(
            v, [0.5 * (denom + 1)] * 2 + [denom - 2] + [0.5 * (denom + 1)] * 2
        )
        o, m, i = v[:3]
        assert 10 * o + 4 * m + 2 * i == 9 * denom + 3
        assert 2 * o + 2 * m + i == 3 * denom
    assert np.array_equal(
        5 * expectation(u) + 12 * expectation(marked), [11, 7, 15, 7, 11]
    )


def test_stationary_certificate_and_receipt():
    r = t.report()
    assert r == json.loads(t.OUT.read_bytes())
    assert r["chart"] == json.loads(t.pair.six_radii.OUT.read_bytes())["chart"]
    assert r["commutant_dimension"] == 2
    assert r["balanced"]["determinant"] == ["1/17", "5/17", "5/17", "1/17"]
    assert r["balanced"]["equal"] == ["4/17", "4/17", "1/17", "4/17", "4/17"]
    assert r["marked"]["equal"] == ["3/17", "5/17", "1/17", "5/17", "3/17"]
    assert r["marked"]["determinant"] == ["7/51"] * 4
    assert r["nearby"]["instantaneous_matching_sums"] == ["10/9", "17/9"]
