"""Grid certificates for the native bridge and one triple with its idle count.

For n≤90 the degree-32 turn error is below 3e-8 in operator norm:
exp(4) (6n·60 + 3n) / Q + 4**33/33!, allowing 6/Q per generator entry.
Three computed turns on the basis and one on its phase labels leave less
than 2e-7 total residual. The true unitary has a line in each disjoint disk.
"""

from fractions import Fraction
import json
from math import factorial
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur

from . import local_join as j
from .test_fragment_flow import PI, Q, dot, small, turn


def certificate(sector, layers):
    n = len(sector.words)
    assert n in (6, 90) and len(layers) == 3
    eye = np.eye(n, dtype=np.int64)
    electric = np.diag((np.array(sector.fluxes, dtype=np.int64) ** 2).sum(axis=1))
    assert electric.max() <= 54
    # Rows use the actual label permutation with the associated flux update.
    steps = []
    u = eye
    for layer in layers:
        assert len(layer) <= 2
        exchange = sum((eye - eye[sector.swaps[k]] for k in layer), np.zeros_like(eye))
        assert np.max(abs(exchange).sum(axis=1)) <= 4
        steps.append((Q * electric) // 108 + (PI * exchange) // 4)
        u = expm(-1j * sector._generator(layer)) @ u

    # Only the candidate vectors and angles come from floating point.
    diag, vectors = schur(u, output="complex")
    order = np.argsort(-np.angle(np.diag(diag)) % (2 * np.pi))
    v = vectors[:, order]
    q = np.rint((-np.angle(np.diag(diag)[order]) % (2 * np.pi)) * Q).astype(np.int64)
    assert 0 < q.min() < q.max() < 2 * PI
    x = np.rint(v.real * Q).astype(np.int64), np.rint(v.imag * Q).astype(np.int64)
    small(dot((x[0].T, -x[1].T), x), (Q * eye, np.zeros_like(eye)))
    y = x
    for h in steps:
        y = dot(turn(h), y)
    theta = q - 2 * PI * (q > PI)
    assert max(abs(theta)) < 4 * Q
    small(y, dot(x, turn(np.diag(theta))))
    spacing = min(np.diff([*q, q[0] + 2 * PI]))
    # Chord ≥ arc − arc³/24 at the lower limit. Subtract two ray errors.
    arc = Fraction(386 if n == 90 else 43340, 10**6)
    assert Fraction(int(spacing) - 4, Q) > arc
    assert arc - arc**3 / 24 - Fraction(4, 10**7) > Fraction(
        380 if n == 90 else 43000, 10**6
    )
    return q, x


def test_full_bridge():
    assert 90 * (32 * 2**23) ** 2 < 2**63
    assert (
        3141592653589793238 * Q // 10**18 <= PI <= 3141592653589793239 * Q // 10**18 + 1
    )
    assert Fraction(55 * (6 * 90 * 60 + 3 * 90), Q) + Fraction(
        4**33, factorial(33)
    ) < Fraction(3, 10**8)
    full, _, _, _ = j.setup()
    assert len(full.words) == 90
    certificate(full, full.layers)


def test_half_prices_and_parity():
    _, s, _, _ = j.setup()
    q, x = certificate(s, (*s.layers, ()))
    row = json.loads(Path(j.__file__).with_suffix(".json").read_bytes())
    assert len(q) == 6 and row["unit"] == 10**8
    for line, reported in zip(q, row["local_prices"], strict=True):
        assert abs(int(line) * row["unit"] - reported * Q) < Q
    flip = [s.words.index(tuple(4 - k if k != 5 else 5 for k in w)) for w in s.words]
    # Complement is an involution commuting with every visit. A simple
    # eigenline has one of its signs. The opposite sign is orthogonal.
    assert np.array_equal(np.array(flip)[flip], np.arange(6))
    assert np.array_equal(np.array(s.fluxes)[flip], s.fluxes)
    for perm in s.swaps:
        assert np.array_equal(perm[flip], np.array(flip)[perm])
    sign = np.array([1, -1, 1, -1, 1, -1])
    for part in x:
        assert np.max(abs(part[flip] - part * sign)) < 1000
