"""Finite inverse response, Hessian symmetry and common-ratio error floors."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import inverse_field as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
RAW = Path(m.source.__file__).with_suffix(".json").read_bytes()
BASE = json.loads(RAW)


def bounded_inverse(b):
    """Nominal coefficients and absolute errors, all rational."""
    e = np.full(b.shape, Q(0))
    for n, i, j in np.ndindex(b.shape):
        if abs(i - j) <= n and (n + i + j) % 2 == 0:
            e[n, i, j] = m.SLOPE_ERR
    # The initial block is diagonal, with a strictly positive lower bound.
    assert min(np.diag(b[0] - e[0])) > 0
    v = [m.inverse(b[0])]
    r = [m.inverse(b[0] - e[0]) - v[0]]
    for n in range(1, len(b)):
        h = sum(b[k] @ v[n - k] for k in range(1, n + 1))
        f = sum(
            abs(b[k]) @ r[n - k] + e[k] @ (abs(v[n - k]) + r[n - k])
            for k in range(1, n + 1)
        )
        v.append(-v[0] @ h)
        r.append(v[0] @ f + r[0] @ (abs(h) + f))
    return np.array(v), np.array(r)


def test_appointment_kernel_and_unpaired_term():
    assert sha256(RAW).hexdigest() == DATA["nine_scale_sha256"]
    assert BASE["unit"] == m.UNIT and m.SLOPE_ERR == Q(1, 40000)
    assert np.array_equal(m.source.clock(0) % 2, 1 - np.arange(8) % 2)
    for name, three, five in [("N", 2482, 4932), ("P", 2011, 3620)]:
        b = m.align(BASE[name]["response"]).astype(object) * Q(1, m.UNIT)
        v, r = bounded_inverse(b)
        # Invert both ways. This checks arbitrary source trains, including
        # pulses on alternating sets of four cuts with opposite label parity.
        for n in range(len(v)):
            target = np.eye(8, dtype=int) * (n == 0)
            assert (sum(v[k] @ b[n - k] for k in range(n + 1)) == target).all()
            assert (sum(b[k] @ v[n - k] for k in range(n + 1)) == target).all()
            assert np.array_equal(v[n], v[n].T)
            for i, j in np.ndindex(8, 8):
                if abs(i - j) > n or (n + i + j) % 2:
                    assert v[n, i, j] == r[n, i, j] == 0
        d = np.diag(b[0])
        direct = (
            -b[3, 0, 3]
            + b[1, 0, 1] * b[2, 1, 3] / d[1]
            + b[2, 0, 2] * b[1, 2, 3] / d[2]
            - b[1, 0, 1] * b[1, 1, 2] * b[1, 2, 3] / (d[1] * d[2])
        )
        assert d[0] * d[3] * v[3, 0, 3] == direct
        assert v[1, 3, 0] == r[1, 3, 0] == 0
        assert v[3, 0, 3] + r[3, 0, 3] < -Q(three, 100000)
        assert v[5, 0, 3] + r[5, 0, 3] < -Q(five, 100000)
        # The shifted source hypotheses with centres 0 and 4 fail too.
        assert v[0, 0, 0] - r[0, 0, 0] > v[8, 0, 0] + r[8, 0, 0] + Q(38, 100)


def test_retarded_response_with_symmetric_equation():
    # Control with reciprocal adjacent off-diagonals and one field per cut.
    eye = np.eye(8, dtype=int).astype(object) * Q(1)
    adj = np.eye(8, k=1, dtype=int)
    a = -(adj + adj.T).astype(object) * Q(1, 4)
    h = [eye, a, 0 * eye, a, eye] + [0 * eye] * 5
    b = [eye]
    for n in range(1, len(h)):
        b.append(-sum(h[k] @ b[n - k] for k in range(1, n + 1)))
    assert b[3][0, 3] == Q(1, 64)
    v, _ = bounded_inverse(np.array(b))
    assert np.array_equal(v, h)
    assert np.array_equal(v[:5], v[4::-1].transpose(0, 2, 1))
    assert np.all(v[5:] == 0)


def test_common_ratio_minimax():
    for name, absolute, relative in [("N", 79282, 69751), ("P", 128792, 118742)]:
        equal, alt = (DATA[name][key] for key in ("constant", "alternating"))
        # Closest endpoints allowing calibration, the tail and rounding.
        low = Q(alt[0][0], equal[0][1])
        high = Q(alt[1][1], equal[1][0])
        assert low > high > 0
        assert (low - high) / 2 > Q(absolute, 10**6)
        assert (low - high) / (low + high) > Q(relative, 10**6)
        for p, norm in [((low + high) / 2, 0), (2 * low * high / (low + high), 1)]:
            assert (low - p) / low**norm == (p - high) / high**norm
