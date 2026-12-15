"""Integer tests on colour words, including the independent donor and sharp controls."""

from fractions import Fraction as F
from itertools import combinations, permutations
import json

import numpy as np

from . import colour_split as c


def det():
    a = np.zeros((3,) * 3, dtype=np.int64)
    for i, j, k in permutations(range(3)):
        a[i, j, k] = (j - i) * (k - i) * (k - j) // 2
    return a


def odd(v, i, j):
    # Also works on a matrix of purifications, labelled on its last axis.
    return F(int(((v - v.swapaxes(i, j)) ** 2).sum()), 4 * int((v**2).sum()))


def mean(v):
    return sum(odd(v, i, j) for i, j in combinations(range(6), 2)) / 15


def test_threshold_and_support():
    # The ten products of determinants span all possible output colours.
    d = det()
    x = np.multiply.outer(d, d)
    labels = set(range(6))
    singlets = []
    for a in combinations(range(6), 3):
        if 0 in a:
            singlets.append(x.transpose(np.argsort(a + tuple(sorted(labels - set(a))))))
    z = np.stack(singlets, axis=-1)
    u = z.reshape(729, 10)
    assert np.trace(u.T @ u) == 5 * 72 and np.array_equal(u @ (u.T @ u), 72 * u)
    assert np.array_equal(
        sum(z.swapaxes(i, j) for i, j in combinations(labels, 2)), -3 * z
    )
    # All cross terms of the ten spanning vectors reduce to I on one
    # and span{I, swap} on two. Permuting slots preserves the span.
    a = z.reshape(3, 3, 3**4, 10)
    gram = np.einsum("ijna,klnb->ijklab", a, a)
    eye = np.eye(3, dtype=np.int64)
    unit = np.einsum("ik,jl->ijkl", eye, eye)
    assert np.array_equal(
        gram,
        unit[..., None, None] * gram[0, 1, 0, 1]
        + unit.swapaxes(0, 1)[..., None, None] * gram[0, 1, 1, 0],
    )
    product = np.einsum("ij,klm,n->ijklmn", d[:, :, 2], d, eye[2])
    assert mean(product) == F(8, 15)
    assert mean(x) == F(3, 5)  # Integer-charge split escapes the witness.


def test_all_pairs_and_reunion():
    # On symmetric pairs the four-site swap sum has roots 0,2,6.
    a = np.eye(81, dtype=np.int64).reshape((3,) * 4 + (81,))
    h = sum(a.swapaxes(i, j) for i, j in combinations(range(4), 2)).reshape(81, 81)
    y = a + a.swapaxes(0, 1)
    y = (y + y.swapaxes(2, 3)).reshape(81, 81)
    assert not (h @ (h @ h - 8 * h + 12 * np.eye(81, dtype=np.int64)) @ y).any()
    # A product across the first pair attains the biseparable maximum.
    alt = det()[:, :, 2]
    z = np.einsum("ik,jl->ijkl", alt, alt)
    z = z + z.swapaxes(0, 1)
    z = z + z.swapaxes(2, 3)
    ctl = np.multiply.outer(np.diag([0, 0, 1]), z)
    assert (odd(ctl, 1, 2), odd(ctl, 3, 4)) == (F(1, 2), F(3, 4))

    # Project alternating triples 135,246 onto three even pairs.
    s = np.einsum("ikm,jln->ijklmn", det(), det())
    for i in (0, 2, 4):
        s = s + s.swapaxes(i, i + 1)
    assert all(
        odd(s, i, j) == (0 if i // 2 == j // 2 else F(3, 4))
        for i, j in combinations(range(6), 2)
    )
    # Exchange the first pair with an independent even pair. Its reduced
    # density is exactly I_even/6. Generate that pair by reusing a pure J
    # colour factor and tracing out the other guide after the swap.
    r = s.reshape(9, 81)
    e = np.eye(9, dtype=np.int64).reshape(3, 3, 9)
    assert np.array_equal(
        12 * r @ r.T, (r * r).sum() * (e + e.swapaxes(0, 1)).reshape(9, 9)
    )
    joined = np.multiply.outer(s, s)
    swapped = joined.swapaxes(0, 6).swapaxes(1, 7)
    assert mean(swapped) == F(17, 45)
    assert (odd(swapped, 1, 2), odd(swapped, 3, 4)) == (F(1, 3), F(3, 4))
    assert all(odd(swapped, i, i + 1) == 0 for i in (0, 2, 4))
    assert F(2, 5) * (odd(s, 1, 2) - odd(swapped, 1, 2)) / 2 == F(1, 12)


def bounds(v):
    a, b, u, w = np.asarray(v) / 10**12
    mid = (a + b) / 2
    radius = np.linalg.norm([a - mid, u - mid, w - mid])
    return mid - radius, mid + radius


def test_native():
    data = json.loads(c.OUT.read_bytes())
    old = json.loads(c.m.OUT.read_bytes())
    for name in ("manifest", "holders", "slots", "scale"):
        assert data[name] == old[name]
    assert data["slots"] == [2, 1, 2, 3, 4, 2, 1, 4, 3, 2, 1, 2, 3]
    raw = c.report()
    for side in "NP":
        r = data[side]
        assert r["opening"] == old[side]["first"]
        for k, v in r.items():
            np.testing.assert_allclose(v, raw[side][k], rtol=0, atol=2)
        for k in ("left_odd", "right_odd"):
            assert max(abs(4 * np.array(r[k]) - 3 * np.array(r["both"]))) <= 4
        # Independent stock/vacancy probability bounds at A on the two
        # required +1 moves. Each changes a squared cut by at most 11.
        a = np.pi / 4
        t = np.hypot(a, 11 / 216)
        p = (a * np.sin(t) / t) ** 2
        assert p > 0.4995
        assert bounds(np.array(r["both"]) - p**2 * np.array(r["ready"]))[0] > 0
        assert bounds(np.array(r["ready"]) / 4 - np.array(r["both"]))[0] > 0
        eps = 4e-8
        assert bounds(r["both"])[0] - eps > (0.000047 if side == "N" else 0.000028)
        assert (bounds(r["left"])[0] - eps) * np.pi / 12 > (
            0.000090 if side == "N" else 0.000080
        )
