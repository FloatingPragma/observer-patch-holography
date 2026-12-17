"""Independent finite checks of the colour-vacuum scaling argument."""

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import colour_derivatives as der
import weak_square as square


def test_ordered_derivatives_and_route_change():
    rows = der.report()
    stored = json.loads((ROOT / "receipts" / "colour_derivatives.json").read_text())
    for a, b in zip(rows, stored, strict=True):
        assert a == pytest.approx(b, rel=2e-4, abs=1e-7)
    assert max(r["gauge_error"] for r in rows) < 1e-9
    assert min(r["opposite_sign_error"] for r in rows) > 3
    for key in [
        "field_error",
        "magnetic_energy_error",
        "path_change",
        "commutator_error",
        "force_error",
    ]:
        e = [r[key] for r in rows]
        assert e[-1] < 0.01 * e[0] and np.all(np.diff(e) < 0)


def test_true_crossing_terms_and_rejected_threshold():
    single = {(0, 0): 1}
    assert square.magnetic(2, single) == {(0, 0): 24, (0, 1): -4, (1, 0): -4}
    # Deleting the edges outside a trial space would falsely give residual zero.
    mu, res = square.residual(2, single)
    assert mu == 24 and 32 <= res**2 < 33
    with pytest.raises(ValueError):
        square.inertia(2, 3)
    with pytest.raises(ArithmeticError):
        square.quotient_bounds((1, 2), (1, 2), (-1, 1))


def test_directed_rounding():
    for left in [(-11, -4), (-3, 5), (1, 8)]:
        for right in [(-12, -1), (0, 2), (-7, 3)]:
            for pivot in [(-4, -1), (1, 4)]:
                lo, hi = square.quotient_bounds(left, right, pivot)
                extremes = [F(i * j, k) for i in left for j in right for k in pivot]
                assert lo <= min(extremes) < lo + 1
                assert hi - 1 < max(extremes) <= hi
    for x in [F(1, 4), F(3, 2), F(4)]:
        lo, hi = square.exp_minus(x)
        assert lo < hi and hi - lo < F(1, 10**20)
        assert float(lo) == pytest.approx(np.exp(-float(x)), abs=1e-15)


def test_elementary_curl_and_oscillator_defect():
    # Full periodic cubic incidence, built in position space.
    m = 3
    eye = np.eye(m)
    shift = np.roll(eye, -1, axis=0) - eye
    x, y, z = [
        np.kron(np.kron(*row[:2]), row[2])
        for row in [(shift, eye, eye), (eye, shift, eye), (eye, eye, shift)]
    ]
    blank = np.zeros_like(x)
    d = np.block([[blank, -z, y], [z, blank, -x], [-y, x, blank]])
    zero = np.zeros_like(d)
    j = np.block([[zero, d], [-d.T, zero]])
    u, f, v = np.linalg.svd(j)
    s = u[:, f > 1e-9] @ v[f > 1e-9]
    mag = (v.T * f) @ v
    assert np.allclose(j @ s, -mag)
    assert np.allclose(s, -s.T)
    cov = (mag + 1j * j) / 2
    assert np.min(np.linalg.eigvalsh(cov)) > -1e-12
    assert np.linalg.norm(cov @ (np.eye(len(j)) - 1j * s)) < 1e-11
    assert np.linalg.norm(cov @ (np.eye(len(j)) + 1j * s)) > 1
    k = np.indices((m, m, m))
    omega = 2 * np.sqrt((np.sin(np.pi * k / m) ** 2).sum(axis=0))
    assert f.sum() == pytest.approx(4 * omega.sum(), abs=1e-10)


@pytest.mark.parametrize("k", [2, 3, 4, 6, 8])
def test_spectral_enclosures(k):
    proof = square.certify(k)
    prior = json.loads((ROOT / "receipts" / "weak_square.json").read_text())
    item = next(x for x in prior["examples"] if x["k"] == k)
    for key in (
        "gap",
        "energies",
        "magnetic_variance",
        "normalized_lag_quarter",
        "normalized_first_weight_at_least",
    ):
        assert np.asarray(proof[key]) / 1e8 == pytest.approx(
            np.asarray(item[key]) / 1e8, abs=1e-5
        )
    assert proof["normalized_first_weight_at_least"] > 99_000_000
    assert proof["gap"][1] - proof["gap"][0] <= 2
    if k == 8:
        assert 3.9804 <= proof["gap"][0] / 1e8 <= proof["gap"][1] / 1e8 <= 3.98041
