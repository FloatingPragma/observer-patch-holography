"""Exact finite-window price limits from integer frequencies of both quadratures."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import phase_price as m

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
U = 10**7


def rates():
    p = np.array(SAVED["sweep_ports"])
    assert SAVED["unit"] == U and p.shape == (20, 2, 22, 22)
    assert p.dtype == np.int64 and 0 <= p.min() <= p.max() <= U
    x, y = (2 * p - U).transpose(1, 0, 2, 3)
    assert max(abs(x).max(), abs(y).max()) < U
    return x, y


def test_same_free_returns():
    # All 902 return rates and both independent early interferometers.
    raw = m.SOURCE.read_bytes()
    prior = json.loads(raw)
    assert SAVED["free_beat_sha256"] == sha256(raw).hexdigest()
    for key in ("release", "manifest_sha256"):
        assert SAVED[key] == prior[key]
    x, y = rates()
    for k, (v, row) in enumerate(zip((x + 1j * y) / U, prior["stops"], strict=True)):
        if k == 0:
            p = np.array(m.f.rates(v))
        else:
            p = np.array(m.f.probabilities((abs(v) ** 2).sum(0)))
        assert max(abs(p - row["returns"])) < 10**7
        for key, j in (("N_P", 3), ("N_fragments", 6)):
            if key in row:
                a = m.f.moment(row[key])
                assert abs(a - v[0, 0] * v[j, j].conj()) < 1e-7
    # One-sweep phase-only accept amplitude (1 - i z)/2.
    p = SAVED["sweep_ports"][0][1]
    assert p[0][0] < 4210000 and p[6][6] > 5120000


def positive(a, b):
    # Matrix (a+i b) / U^2. Only the proposal uses floating point.
    size = len(a)
    assert a.dtype == b.dtype == np.int64 and size <= 484
    assert np.array_equal(a, a.T) and np.array_equal(b, -b.T)
    assert max(abs(a).max(), abs(b).max()) < U**2
    h = (a + 1j * b) / U**2
    q = np.linalg.cholesky(h - 0.00003 * np.eye(size))
    # Products bounded by 2 * 484 * (8 U)^2 < 6.2e18 even before cancellation.
    c, d = (np.rint(t * (10 * U)).astype(np.int64) for t in (q.real, q.imag))
    assert max(abs(c).max(), abs(d).max()) < 8 * U
    r = 100 * a - (c @ c.T + d @ d.T)
    s = 100 * b - (d @ c.T - c @ d.T)
    assert max(abs(r).max(), abs(s).max()) < U**2
    assert (2 * r.diagonal() > (abs(r) + abs(s)).sum(1)).all()


def test_price_gram():
    x, y = rates()
    j = np.arange(21)
    t = j - j[:, None]

    def toeplitz(v, sign):
        ref = np.zeros((22, 22), dtype=np.int64)
        z = np.concatenate(([ref], v, sign * v[::-1].transpose(0, 2, 1)))
        return z[t].transpose(0, 2, 1, 3).reshape(462, 462)

    a, b = toeplitz(x, 1) * U, toeplitz(y, -1) * U
    eye = np.eye(462, dtype=np.int64)
    # Each of 440 entries per row costs at most 2 sqrt(2) / U.
    err = 440 * 3 * U
    positive((384 * U**2 // 1000 - err) * eye + a, b)
    positive((461 * U**2 // 1000 - err) * eye - a, -b)


def test_every_pair():
    x, y = rates()
    eye = np.eye(22, dtype=np.int64)
    # D = L (x) I - I (x) L. Expand D*D+DD* before forming products.
    # At most 20 * (8 * 22 + 8) products of entries bounded by U per cell.
    re = np.zeros((484, 484), dtype=np.int64)
    im = np.zeros_like(re)
    for a, b in zip(x, y, strict=True):
        r = a.T @ a + b.T @ b + a @ a.T + b @ b.T
        s = a.T @ b - b.T @ a + b @ a.T - a @ b.T
        c = np.kron(a.T, a) + np.kron(b.T, b)
        d = np.kron(a.T, b) - np.kron(b.T, a)
        re += np.kron(r, eye) + np.kron(eye, r) - 2 * (c + c.T)
        im += np.kron(s, eye) + np.kron(eye, s) - 2 * (d - d.T)
    positive(247 * U**2 // 1000 * np.eye(484, dtype=np.int64) - re, -im)
    error = Q(2 * 22 * 3, U)
    assert 40 * (4 + error) * error < Q(3, 1000)
