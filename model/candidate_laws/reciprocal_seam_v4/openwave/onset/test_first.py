"""Scalar rotation check and independent tests of the two-count inequality."""

import json
import numpy as np
from mpmath.ctx_iv import MPIntervalContext

from model.candidate_laws.reciprocal_seam_v4.openwave.onset import first


def test_first():
    saved = json.loads((first.HERE / "first.json").read_bytes())
    first.check(first.result(), saved)
    iv = MPIntervalContext()
    iv.dps = 40
    g = iv.pi / 4
    w = iv.sqrt(g * g + iv.mpf(1) / 576)
    p = (g * iv.sin(w) / w) ** 2
    p2 = (g * iv.sin(2 * w) / w) ** 2
    assert abs(saved["active"]["predicted"] - p) < 1e-13
    assert abs(saved["active"]["overlap"] - iv.sqrt(1 - p)) < 1e-13
    assert abs(saved["active"]["span"] - iv.sqrt(p)) < 1e-13
    assert abs(saved["active"]["one_transition_control"] - p2) < 1e-13
    assert (1 - iv.sqrt(1 - p2 + iv.mpf(".0001"))) / 2 > iv.mpf(".47302")


def test_bound():
    x = np.diag([1.0, 0.0])
    rng = np.random.default_rng(2026120113)
    for _ in range(100):
        w = np.linalg.qr(rng.normal(size=(8, 2)) + 1j * rng.normal(size=(8, 2)))[0]
        ks = w.reshape(4, 2, 2)

        def channel(r):
            return sum(k @ r @ k.conj().T for k in ks)

        y = channel(x)
        assert y[1, 1].real >= first.floor(channel(y)[1, 1].real) - 1e-14
    for a in np.linspace(0, np.pi / 4, 17):
        u = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
        assert abs(u[1, 0] ** 2 - first.floor(min(1.0, (u @ u)[1, 0] ** 2))) < 1e-8
