"""Independently bound the recovery probability and check prior signed launches."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import common as m

SCALE = 10**12
SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    actual, expected = m.read(), SAVED.copy()

    # Last-bit arithmetic can straddle a quantizer boundary across platforms.
    # Only the cross-product entries get this tolerance. The exact certificates
    # below use the unmodified integers from the deposited bank.
    def compare(a, b):
        assert set(a) == set(b) == {"real", "imag"}
        for k in a:
            x, y = np.asarray(a[k]), np.asarray(b[k])
            assert x.shape == y.shape and x.dtype.kind == y.dtype.kind == "i"
            assert np.max(abs(x - y)) <= 2

    compare(actual.pop("gram"), expected.pop("gram"))
    a, b = actual.pop("witness"), expected.pop("witness")
    assert a.keys() == b.keys()
    for t in a:
        compare(a[t], b[t])
    check(actual, expected)


def gram():
    a = m.e.decode(SAVED["gram"])
    assert a.shape == (96, 96) and np.array_equal(a, a.conj().T)
    assert np.max(abs(a)) <= SCALE and np.array_equal(a, np.rint(a))
    return a


def test_independent_terminals():
    # Each of the 36 sharp and interference inputs at each age. Recover the
    # monitored comparison via G = F-D before evaluating those frequencies.
    path = Path(m.__file__)
    free = json.loads(path.with_name("octet.json").read_bytes())
    quiet = json.loads(path.with_name("intact.json").read_bytes())
    assert free["manifest"] == quiet["manifest"] == SAVED["manifest"]
    assert SAVED["scale"] == SCALE
    eye = np.eye(6)
    rays = list(eye)
    for a, b in combinations(eye, 2):
        rays.extend((a + z * b) / np.sqrt(2) for z in (1, 1j))
    probes = np.array(rays).T
    h = gram() / SCALE
    for k, t in enumerate(range(48, 80, 4)):
        j = np.arange(6) + 6 * k
        for record, key, unit, gain in (
            (free, "compact", free["unit"], 0),
            (quiet, "quiet_compact", SCALE, -1),
        ):
            v = np.zeros((96, 36), complex)
            v[j] = probes
            v[j + 48] = gain * probes
            out = np.einsum("ij,ij->j", v.conj(), h @ v)
            bank = np.array(record["series"][str(t)]["banks"][key])
            np.testing.assert_allclose(
                out, bank / unit, atol=0.5 / unit + 5e-12, rtol=0
            )


def integer(x):
    # Convert once. All matrix products involving this array use Python ints.
    return np.rint(x).astype(np.int64).astype(object)


def bracket(y, lower, upper):
    """The success probabilities and Gram entries use trillionths."""
    h = gram()
    a, b = integer(h.real), integer(h.imag)
    cost = y.T @ y
    z = a - lower * cost
    # The Cholesky factor is only a proposal. Check strict diagonal dominance
    # of the remaining Hermitian difference with an integer margin.
    q = np.linalg.cholesky((h - lower * cost) / SCALE - 1.001e-5 * np.eye(96))
    u, v = integer(q.real * SCALE), integer(q.imag * SCALE)
    c = SCALE * z - (u @ u.T + v @ v.T)
    d = SCALE * b - (v @ u.T - u @ v.T)
    assert np.array_equal(c, c.T) and np.array_equal(d, -d.T)
    assert min(2 * c.diagonal() - (abs(c) + abs(d)).sum(1)) > 10**19

    # A single complex rational vector refutes the upper price. Independently
    # maximize the requested output norm on the unit sphere of the Gram norm.
    x = np.linalg.solve(h / SCALE, y.T)
    values, directions = np.linalg.eigh(y @ x)
    witness = x @ directions[:, -1]
    witness /= np.linalg.norm(witness)
    u, v = integer(witness.real * SCALE), integer(witness.imag * SCALE)
    z = a - upper * cost
    assert u @ z @ u + v @ z @ v - 2 * (u @ b @ v) < 0
    assert lower < SCALE / values[-1] < upper


def test_probabilities():
    tagged = np.eye(48, 96, dtype=np.int64)
    common = np.tile(np.eye(6, dtype=np.int64), (1, 8)) @ tagged
    bracket(tagged, 85_460_000_000, 85_478_160_000)
    bracket(common, 14_470_000_000, 14_474_300_000)

    # One realization of X with this Gram matrix. The label-free receiver
    # must act with the same phase on all eight F blocks and annihilate D.
    x = np.linalg.cholesky(gram() / SCALE).conj().T
    for y, rate in ((tagged, 0.085), (common, 0.014)):
        r = np.linalg.solve(x.T, y.T).T * np.sqrt(rate)
        assert np.linalg.norm(r, 2) < 1
        np.testing.assert_allclose(r @ x, np.sqrt(rate) * y, atol=1e-14, rtol=0)


def test_held_outputs():
    # Orthogonal projection onto the calibrated columns in a square-root
    # representation. The minimum-norm reader vanishes outside their span.
    x = np.linalg.cholesky(gram() / SCALE).conj().T
    tagged = np.sqrt(0.085) * np.eye(48, 96)
    r = np.linalg.solve(x.T, tagged.T).T

    def apply(t):
        cross = m.e.decode(SAVED["witness"][str(t)]) / SCALE
        return r @ np.linalg.solve(x.conj().T, cross)

    def limits(a):
        return np.linalg.eigvalsh(a.conj().T @ a)[[0, -1]]

    for j, t in enumerate(range(48, 80, 4)):
        result = apply(t)
        wrong = np.delete(result, np.arange(6) + 6 * j, axis=0)
        assert limits(wrong)[0] > 1e-6
        row = SAVED["summary"]["kick"][j]
        assert row["count"] == t
        np.testing.assert_allclose(limits(wrong), row["wrong_age"], atol=1e-14, rtol=0)
        np.testing.assert_allclose(limits(result), row["total"], atol=1e-14, rtol=0)
    for j, t in enumerate((44, 80)):
        free, monitored = np.split(apply(t), 2, axis=1)
        assert max(limits(free)[1], limits(monitored)[1]) < 0.006
        row = SAVED["summary"]["extrapolation"][j]
        assert row["count"] == t
        for key, signal in zip(
            ("free", "monitored", "difference"),
            (free, monitored, free - monitored),
            strict=True,
        ):
            np.testing.assert_allclose(limits(signal), row[key], atol=1e-14, rtol=0)


def test_local_contact_calibration():
    from ..row_15 import calibrated as c

    data = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    assert data["manifest_sha256"] == SAVED["manifest"]
    eps = 1e-9
    rates = [row["rates"] for row in data["calibration"]]
    assert np.max(rates) < 0.548
    assert (1 + 0.548) * eps / (1 / 3 - eps) < 5e-9
    bands = c.fit(rates, "5e-9")
    dg, dc = 6.4e-9, 1.49e-9
    for k, x, cap in (("g", np.pi / 4, dg), ("chi", 1 / 108, dc)):
        lo, hi = c.r.band(bands[k])
        assert x - cap < lo <= x <= hi < x + cap
    witness = 480 * np.sqrt(2) * eps + 48 * np.sqrt(2) / SCALE
    eta = 1.0e-5 - witness
    assert eta > 9.32e-6
    error = np.sqrt(40) * 76 * (244 * dc + 8 * dg)
    assert error < 0.0002
    for p, limit in ((0.085, 0.08546), (0.014, 0.01447)):
        assert error**2 < eta * (1 - p / limit)
