"""Independent finite gate, signed-sector and pilot checks."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium import (
    response as r,
)

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "response.json").read_text())


def test_writes_and_echo():
    # The swap restores all support labels except the selected pair. It changes
    # the electric register with the observed charge, in either direction.
    for i, sign in enumerate((0, 1, -1)):
        expected = r.P * np.array([sign] * 6 + [1])
        np.testing.assert_array_equal(r.tour(sign), expected)
        np.testing.assert_array_equal(r.tour(sign, True), -expected)
        np.testing.assert_array_equal(DATA["writes"][i], expected)
        first, second, c, d = r.cell(i)
        assert np.array_equal(first + second, c + d)
        outside = set(map(tuple, [second, c, d]))
        assert not outside.intersection(map(tuple, r.g.V))
    # Recover the sign and factor 1/2 of the current using the full swap
    # generator. Take the odd combination in both the pilot and exposure.
    rng = np.random.default_rng(312)
    pilot = rng.normal(size=7)
    for sign in (0, 1, -1):
        k = r.tour(sign)
        psi = np.array([1.0, 1.0]) / np.sqrt(2)
        alpha = -k @ pilot / r.KAPPA

        def population(a, t):
            S = np.array([[0, np.exp(1j * t * alpha)], [np.exp(-1j * t * alpha), 0]])
            out = np.cos(a / 2) * psi + 1j * np.sin(a / 2) * (S @ psi)
            return abs(out[1]) ** 2

        diff = sum(i * j * population(i, j) for i, j in product((-1, 1), repeat=2)) / 4
        np.testing.assert_allclose(diff, np.sin(1) * np.sin(alpha) / 2, atol=1e-15)


def test_signed_kernel():
    rng = np.random.default_rng(7826)
    z = rng.normal(size=(9, 4, 6, 6)) + 1j * rng.normal(size=(9, 4, 6, 6))
    u, v = rng.normal(size=(2, *z.shape))
    measured = r.kernel(z, np.cos(u) * np.cos(v), np.sin(u) * np.sin(v))
    signed = sum(
        np.exp(-s * t * z.conj() - 1j * (s * u + t * v))
        for s, t in product((-1, 1), repeat=2)
    )
    np.testing.assert_allclose(measured, -signed.imag.sum(axis=(0, 2)) / 12, atol=2e-15)


def test_pilots_and_controls():
    F, L = DATA["edge"], DATA["circulation"]
    coeff = (
        F * L * 4**4 * DATA["source"] * np.pi * r.g.K**2 / (16 * r.H * r.KAPPA * r.g.C)
    )
    assert abs(DATA["coefficient"] / coeff - 1) < 1e-12
    assert len(DATA["records"]) == 28
    for row in DATA["records"]:
        v0, p, m = np.array(row["slopes"]).T
        shift = row["index"]
        R = np.linalg.norm(row["position"] @ r.g.B)
        assert abs(row["leading_ratio"] - shift * R / (coeff * row["copies"])) < 1e-10
        assert abs(row["leading_ratio"] - 1) < (0.009 if row["copies"] == 1 else 0.030)
        assert abs(row["half_source"] - 0.5) < 1e-12
        assert abs(row["loop_ratio"] - 1) < (0.03 if row["copies"] == 1 else 0.29)
        if R == 64:
            assert abs(row["matched_ratio"] / (121 / 81) - 1) < 0.0005
        # Project the entire operator, including the unsuppressed edge term
        # if only the straight gate were present, onto each transverse mode.
        for i, solid in enumerate(row["pilots"]):
            u = np.exp(0.3j * np.cos(np.arange(6) * np.pi / 3 - i * np.pi / 6))
            w = (1 - u.real).sum()
            d = (np.roll(u, -1) - u) / w
            direct = (2 * L * v0 * abs(d) ** 2).mean()
            projected = (p * abs(1 + d) ** 2 + m * abs(1 - d) ** 2).mean() - direct
            assert direct > 0
            assert abs(solid / shift - projected / (p + m).mean()) < 1e-12
            assert abs(solid / shift - 1) < 0.0081
    assert (
        max(
            abs(v / row["index"] - 1)
            for v, row in zip(DATA["coarse_index"], DATA["records"][:14], strict=True)
        )
        < 0.00022
    )


def test_geometrical_forecast():
    # Independent quadrature of slowness and transverse wave-vector change.
    forecast = DATA["forecast"]
    b, s = forecast["impact"], forecast["half_length"]
    x, w = np.polynomial.legendre.leggauss(32)
    rho = np.hypot(b, s * x)
    assert 2 * s / r.g.C < b - 12
    delay = s * DATA["coefficient"] * (w @ (1 / rho)) / r.g.C
    inward = s * DATA["coefficient"] * (w @ (b / rho**3))
    assert abs(delay / forecast["delay"] - 1) < 1e-12
    assert abs(inward / forecast["inward"] - 1) < 1e-12
