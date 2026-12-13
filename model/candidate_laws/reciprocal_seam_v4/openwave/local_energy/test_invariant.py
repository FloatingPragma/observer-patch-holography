"""Check the receiver determinant against a direct phase-space orbit."""

import json
from pathlib import Path

import numpy as np
from sympy import isprime

from . import invariant as inv


def test_receipt():
    fixed = json.loads(Path(inv.__file__).with_suffix(".json").read_bytes())
    assert inv.read() == fixed
    assert fixed["active_determinant"] == 247304
    assert fixed["full_rank"] == 101
    assert fixed["bridges"] == [[0, 16], [12, 16], [17, 19], [45, 65]]
    assert inv.hankel_det([0, 1, 0], inv.PRIME) == inv.PRIME - 1


def test_direct_orbit():
    # Second prime. Use the full seam and face matrices at the midpoint,
    # with no reciprocity, electric receiver or Hankel determinant required.
    p = 1_000_003
    assert p != inv.PRIME and isprime(p) and isprime(inv.PRIME)
    c = inv.chart()
    n, f = len(c.seams), c.faces
    assert (n + f) * p**2 < 2**63
    curl = np.array([[col.get(i, 0) for col in c.curl] for i in range(n)], np.int64)
    half = np.eye(n + f, dtype=np.int64)
    half[n:, :n] = (-pow(6, -1, p) * curl.T) % p
    drift = np.eye(n + f, dtype=np.int64)
    gain = np.array(
        [a.denominator * pow(3 * a.numerator, -1, p) % p for a in c.areas],
        dtype=np.int64,
    )
    drift[:n, n:] = curl * gain % p
    step = ((half @ drift % p) @ half) % p
    origin = np.zeros(n + f, dtype=np.int64)
    origin[c.index[inv.ACTIVE]] = 3
    delta = (step @ origin - origin) % p
    orbit = []
    for _ in range(inv.DIM):
        orbit.append(delta)
        delta = step @ delta % p
    a = np.array(orbit).T.copy()
    # At the midpoint the response is the mean of successive endpoint
    # differences, with zero previous difference on the initial launch.
    y = inv.responses(c, inv.ACTIVE, p, inv.DIM)[c.index[inv.HOME]]
    expected = (np.array(y) + np.array([0] + y[:-1])) % p
    assert np.array_equal(2 * a[c.index[inv.HOME]] % p, expected)
    # Direct row reduction of the 132 x 52 array, with no choice of chart basis.
    for i in range(inv.DIM):
        candidates = np.flatnonzero(a[i:, i])
        assert candidates.size
        j = i + candidates[0]
        a[[i, j]] = a[[j, i]]
        a[i] = a[i] * pow(int(a[i, i]), -1, p) % p
        a[i + 1 :] = (a[i + 1 :] - a[i + 1 :, i, None] * a[i]) % p
    assert not a[inv.DIM :].any()
