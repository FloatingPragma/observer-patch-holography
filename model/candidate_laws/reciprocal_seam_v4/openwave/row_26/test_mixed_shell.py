"""Exact ordered exposures and smooth moment-preserving counterexample."""

from itertools import permutations
import json
from math import lcm

import numpy as np
from sympy import Matrix

from . import shell_signs
from .blank_gain import positive


def map_integer():
    # Each column is twice the moment per unit mass, multiplied by 100.
    original = 10 * Matrix([[10, 0, 0], [40, 30, 0], [90, 80, 50]])
    smooth = Matrix([[99, 0, 0, 0], [399, 299, 0, 150], [899, 799, 499, 650]])
    w = Matrix([[-1, 0, 36]]) / 36
    adjusted = smooth[:, :3].inv() * (original - smooth[:, 3] * w)
    weights = adjusted.col_join(w)
    assert smooth * weights == original
    den = lcm(*(int(v.q) for v in weights))
    # Return an integer certificate. The overall positive scale is immaterial.
    return np.array((den * weights).tolist(), dtype=np.int64), den


def waves(word):
    """One sector on each side of the middle stop, before B and after A."""
    basis = sorted(set(permutations(word)))
    ix = {w: i for i, w in enumerate(basis)}
    eye = np.eye(len(basis))
    swaps = np.array(
        [
            eye[[ix[v[:j] + v[j : j + 2][::-1] + v[j + 2 :]] for v in basis]]
            for j in range(4)
        ]
    )
    p = (eye - swaps) / 2
    t = eye - (1 + 1j) * p

    def density(h):
        q = [2 * p[0]]
        d = [(1 - h) * p[0]]
        for j in range(1, 4):
            a = j - (j - h) % 2
            b = 2 * j - 1 - a
            q.append(p[a] + 2 * t[a].conj().T @ p[b] @ t[a])
            d.append(p[a])
        return np.array(q + [2 * p[3]]), np.array(d + [h * p[3]])

    q, d = density(0)
    z, e = density(1)
    a, b = t[0] @ t[2], t[1] @ t[3]
    left = (a @ q @ a.conj().T + z) / 2
    right = (z + b.conj().T @ q @ b) / 2
    for w in (4 * left[4] - p[2], 4 * right[0] - p[1]):
        assert np.array_equal(w @ w, 7 * w)
    energy = (left + right) / 2
    return energy, 2 * energy - d - e


def test_blank_positivity_all_sweep_preparations():
    numer, den = map_integer()
    assert den > 0
    for word in ("00000", "00001", "00011", "00012", "00112"):
        for x in waves(word):
            radial = 64 * np.array([x[2], x[1] + x[3], x[0] + x[4]])
            re, im = radial.real.astype(np.int64), radial.imag.astype(np.int64)
            assert np.array_equal(radial, re + 1j * im)
            for row in numer:
                a, b = (
                    sum(
                        int(k) * v.astype(object)
                        for k, v in zip(row, part, strict=True)
                    )
                    for part in (re, im)
                )
                assert np.array_equal(a, a.T) and np.array_equal(b, -b.T)
                assert not a.sum(axis=1).any() and not b.sum(axis=1).any()
                # The uniform vector is dark. Fix its gauge by zeroing the
                # first coordinate and certify the remaining form exactly.
                a, b = a[1:, 1:], b[1:, 1:]
                positive(np.block([[a, -b], [b, a]]))


def test_target_and_out_of_domain_control():
    # Factor three on psi minus reference. Three rest moments 4,28,68.
    numer, den = map_integer()
    mass = numer @ [2, 2, 0]
    assert 18 * mass[3] == -den
    assert (mass[:3] > 0).all()
    # Physical masses are 12 times our coefficients, divided by 3 for
    # this increment. The integral has the additional factor one half.
    widths = np.maximum(100 * np.array([[1], [4], [9]]) - [1, 101, 401, 250], 0)
    assert np.array_equal(2 * widths @ mass, 100 * den * np.array([4, 28, 68]))
    d = json.loads(shell_signs.OUT.read_bytes())

    def read(name, key):
        return np.array(d["trials"][name][key]) / d["unit"]

    for key, delta in [("energy", [0, 1, 2, 1, 0]), ("pressure", [0] * 5)]:
        observed = read("psi", key) - read("reference", key)
        np.testing.assert_allclose(3 * observed.mean(axis=0), delta, rtol=0, atol=1e-9)
    np.testing.assert_allclose(read("left", "energy")[0], [0, 1, 1, 0, 0], atol=1e-10)
    assert 36 * (numer @ [1, 1, 0])[3] == -den
