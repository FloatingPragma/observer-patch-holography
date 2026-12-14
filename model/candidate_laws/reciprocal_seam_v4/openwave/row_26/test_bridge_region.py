"""Exact bridge identities and independent checks of the simulated sign banks."""

import json
from math import log
from pathlib import Path

import numpy as np
import sympy as sp

from . import bridge_region as b


def projector(i, j):
    v = sp.eye(6).col(i) - sp.eye(6).col(j)
    return v * v.T / 2


def test_all_stationary_mixtures():
    # Exact Gaussian rational check independent of the dispersion formula.
    eye = sp.eye(6)
    a = eye - (1 + sp.I) * (projector(1, 2) + projector(3, 4))
    c = eye - (1 + sp.I) * (projector(0, 1) + projector(2, 3) + projector(4, 5))
    sweep = (c * a).expand()
    defect = projector(0, 2) - projector(0, 1) - sp.diag(2, -3, 1, 0, 0, 0) / 2
    for u in (sweep, sweep.T):
        powers = [eye]
        for _ in range(5):
            powers.append((u * powers[-1]).expand())
        assert all((defect * v).trace().expand() == 0 for v in powers)
        assert sp.Matrix.hstack(*(v.col(0) for v in powers)).det() != 0
    k = sp.Matrix(
        [
            [2, -1 - 3 * sp.I, -7 + 3 * sp.I],
            [-1 + 3 * sp.I, -4, -1 - 3 * sp.I],
            [-7 - 3 * sp.I, -1 + 3 * sp.I, 2],
        ]
    )
    mirror = sp.eye(3)[::-1, :]
    j = sp.eye(3).col_join(mirror)
    delta = j * k * j.T / 6
    assert (a * delta * a.H - delta.conjugate()).expand() == sp.zeros(6)
    assert (sweep * delta * sweep.H - delta).expand() == sp.zeros(6)
    assert all((projector(i, i + 1) * delta).trace() == 0 for i in range(5))
    assert (projector(0, 2) * delta).trace() == sp.Rational(3, 2)
    r = sp.diag(1, 1, 1, 0, 0, 0)
    transverse = r - r * sp.ones(6) * r / 3
    assert transverse == 2 * (projector(0, 1) + projector(1, 2) + projector(0, 2)) / 3
    assert (transverse * delta).trace().expand() == 1


def test_receipt_and_region():
    raw = json.loads(Path(b.__file__).with_name("bridge_region.json").read_bytes())
    assert b.read() == raw
    rays, base, d, pilot = b.directions(raw["source"]["ranks"])

    def entropy(weights):
        local = (rays[:3] * weights) @ rays[:3].conj().T
        ev = np.linalg.eigvalsh(local)
        probs = np.r_[1 - sum(ev), ev]
        assert min(probs) > 0
        return -sum(probs * np.log(probs))

    for name, w in [("fixed", d), ("pilot", pilot)]:
        eps = 1e-6
        slope = (entropy(base + eps * w) - entropy(base - eps * w)) / (2 * eps)
        assert abs(slope - raw["slopes"][name]) < 1e-8
    for row in raw["records"]:
        n = row["step"] / 48
        fixed = row["trial"] == "fixed"
        p = np.array(row["site"]) / b.UNIT
        odd = np.array(row["adjacent"]) / b.UNIT
        contrast = np.array([1, -2, 1] * 2)
        np.testing.assert_allclose(
            p, 1 / 6 + contrast * (n / 3 if fixed else 0), atol=1e-10, rtol=0
        )
        np.testing.assert_allclose(
            odd,
            1 / 12 + np.array([1, 0, 1, 0, 1]) * (0 if fixed else n / 3),
            atol=1e-10,
            rtol=0,
        )
        assert abs(row["end"] / b.UNIT - 1 / 12 - n * (1.5 if fixed else 1 / 3)) < 1e-10
        assert row["end"] == row["end_forecast"]
        assert (
            abs(row["internal_uniform"] / b.UNIT - 1 / 3 + n * (1 if fixed else 4 / 9))
            < 1e-10
        )
    # Assume the stated preparations exactly, and 1e−4 per measured frequency.
    assert (2 * log(4) / 3) * 24 * 6 * 1e-4 < 0.0134
